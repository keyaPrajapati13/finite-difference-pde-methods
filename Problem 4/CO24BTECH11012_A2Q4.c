#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

// ─── Parameters ───────────────────────────────────────────────
#define NX      50
#define LX      1.0
#define TFINAL  0.5
#define C_ADV   1.0     // advection speed

// Roll 12
#define KAPPA   0.020   // diffusion coefficient
#define NU      0.8    // Courant number

double dx;
double dt;
double r;   // diffusion number

// ─── Allocate / free 1D array ──────────────────────────────────
double *alloc_1d(int n)
{
    double *a = (double *)calloc(n, sizeof(double));
    return a;
}

// ─── Initial condition ─────────────────────────────────────────
void initialize(double *u)
{
    for (int i = 0; i < NX; i++)
    {
        double x = i * dx;
        u[i] = exp(-100.0 * (x - 0.25) * (x - 0.25));
    }
}

// ─── Exact solution ────────────────────────────────────────────
double exact(double x, double t)
{
    // shift x by c*t (periodic wrap)
    double xshift = fmod(x - C_ADV * t + 100.0 * LX, LX);
    return (1.0 / sqrt(1.0 + 400.0 * KAPPA * t)) *
           exp(-100.0 * xshift * xshift / (1.0 + 400.0 * KAPPA * t));
}

// ─── L2 error ──────────────────────────────────────────────────
double compute_L2(double *u, double t)
{
    double err = 0.0;
    for (int i = 0; i < NX; i++)
    {
        double x   = i * dx;
        double diff = u[i] - exact(x, t);
        err += diff * diff;
    }
    return sqrt(dx * err);
}

// ═══════════════════════════════════════════════════════════════
// PERIODIC TDMA (Sherman-Morrison for circulant system)
//
// Solves: a*u[i-1] + b*u[i] + c*u[i+1] = d[i]
// with periodic BC: u[-1]=u[N-1], u[N]=u[0]
//
// Uses Sherman-Morrison:
//   Split A = A' + u*v^T  where A' is standard tridiagonal
//   Solve A'*y = d  and  A'*z = u
//   then x = y - (v^T y / (1 + v^T z)) * z
// ═══════════════════════════════════════════════════════════════
void periodic_tdma(int n,
                   double a_sub,   // sub-diagonal (constant)
                   double b_diag,  // main diagonal (constant)
                   double c_sup,   // super-diagonal (constant)
                   double *d,      // RHS (length n)
                   double *x)      // solution (length n)
{
    // Sherman-Morrison modification
    double gamma = -b_diag;   // arbitrary nonzero modifier

    // Modified diagonal
    double b0  = b_diag - gamma;        // b'[0]
    double bn1 = b_diag - a_sub * c_sup / gamma; // b'[n-1]

    // ── Solve A'*y = d ──────────────────────────────────────
    double *alpha = alloc_1d(n);
    double *beta  = alloc_1d(n);
    double *y     = alloc_1d(n);

    // Forward sweep
    alpha[0] = c_sup / b0;
    beta[0]  = d[0]  / b0;

    for (int i = 1; i < n - 1; i++)
    {
        double m  = b_diag - a_sub * alpha[i - 1];
        alpha[i]  = c_sup / m;
        beta[i]   = (d[i] - a_sub * beta[i - 1]) / m;
    }
    {
        double m = bn1 - a_sub * alpha[n - 2];
        beta[n - 1] = (d[n - 1] - a_sub * beta[n - 2]) / m;
        alpha[n - 1] = 0.0; // not needed
    }

    // Back substitution
    y[n - 1] = beta[n - 1];
    for (int i = n - 2; i >= 0; i--)
        y[i] = beta[i] - alpha[i] * y[i + 1];

    // ── Solve A'*z = u_vec ──────────────────────────────────
    // u_vec = [gamma, 0, 0, ..., 0, a_sub]^T
    double *d2    = alloc_1d(n);
    double *z     = alloc_1d(n);
    double *alpha2 = alloc_1d(n);
    double *beta2  = alloc_1d(n);

    d2[0]     = gamma;
    d2[n - 1] = a_sub;
    for (int i = 1; i < n - 1; i++) d2[i] = 0.0;

    // Forward sweep for z
    alpha2[0] = c_sup / b0;
    beta2[0]  = d2[0] / b0;

    for (int i = 1; i < n - 1; i++)
    {
        double m   = b_diag - a_sub * alpha2[i - 1];
        alpha2[i]  = c_sup / m;
        beta2[i]   = (d2[i] - a_sub * beta2[i - 1]) / m;
    }
    {
        double m = bn1 - a_sub * alpha2[n - 2];
        beta2[n - 1] = (d2[n - 1] - a_sub * beta2[n - 2]) / m;
    }

    // Back substitution for z
    z[n - 1] = beta2[n - 1];
    for (int i = n - 2; i >= 0; i--)
        z[i] = beta2[i] - alpha2[i] * z[i + 1];

    // ── Sherman-Morrison correction ──────────────────────────
    // v^T = [1, 0, 0, ..., 0, c_sup/gamma]
    double vTy = y[0] + (c_sup / gamma) * y[n - 1];
    double vTz = z[0] + (c_sup / gamma) * z[n - 1];

    double factor = vTy / (1.0 + vTz);
    for (int i = 0; i < n; i++)
        x[i] = y[i] - factor * z[i];

    free(alpha); free(beta); free(y);
    free(d2); free(z); free(alpha2); free(beta2);
}

// ═══════════════════════════════════════════════════════════════
// SCHEME 4A: FTCS-UW
// u[i]^{n+1} = u[i]^n - nu*(u[i]^n - u[i-1]^n)
//                      + r*(u[i+1]^n - 2*u[i]^n + u[i-1]^n)
// ═══════════════════════════════════════════════════════════════
void ftcs_uw_step(double *u, double *unew)
{
    for (int i = 0; i < NX; i++)
    {
        int im = (i - 1 + NX) % NX;
        int ip = (i + 1) % NX;

        unew[i] = u[i]
                  - NU  * (u[i]  - u[im])
                  + r   * (u[ip] - 2.0 * u[i] + u[im]);
    }
}

// ═══════════════════════════════════════════════════════════════
// SCHEME 4B: BTCS-UW
// u[i]^{n+1} + nu*(u[i]^{n+1} - u[i-1]^{n+1})
//            - r*(u[i+1]^{n+1} - 2*u[i]^{n+1} + u[i-1]^{n+1})
//            = u[i]^n
//
// Rearranged:
// (-nu+r)*u[i-1] + (1+nu+2r)*u[i] + (-r)*u[i+1] = u[i]^n
// ═══════════════════════════════════════════════════════════════
void btcs_uw_step(double *u, double *unew)
{
    double a_s =  -NU - r;      // sub-diagonal  (u[i-1] coefficient)
    double b_d =  1.0 + NU + 2.0 * r; // main diagonal
    double c_s = -r;            // super-diagonal

    // Wait — let's re-derive carefully:
    // u[i+1]^{n+1}*(−r) + u[i]^{n+1}*(1+ν+2r) + u[i−1]^{n+1}*(−ν−r) = u[i]^n
    // So: a = -(nu+r), b = 1+nu+2r, c = -r

    double *d = alloc_1d(NX);
    for (int i = 0; i < NX; i++)
        d[i] = u[i];

    periodic_tdma(NX, a_s, b_d, c_s, d, unew);
    free(d);
}

// ═══════════════════════════════════════════════════════════════
// SCHEME 4C: Crank-Nicolson
//
// LHS: u[i] + (nu/2)*(u[i]-u[i-1]) - (r/2)*(u[i+1]-2u[i]+u[i-1])
//      at level n+1
// RHS: u[i] - (nu/2)*(u[i]-u[i-1]) + (r/2)*(u[i+1]-2u[i]+u[i-1])
//      at level n
//
// LHS coefficients:
//   sub:   -(nu/2 + r/2)  →  -(nu+r)/2
//   diag:   1 + nu/2 + r  →   1 + (nu+2r)/2
//   super: -r/2
// ═══════════════════════════════════════════════════════════════
void cn_step(double *u, double *unew)
{
    double a_s = -(NU + r) / 2.0;
    double b_d =  1.0 + (NU + 2.0 * r) / 2.0;
    double c_s = -r / 2.0;

    double *d = alloc_1d(NX);

    for (int i = 0; i < NX; i++)
    {
        int im = (i - 1 + NX) % NX;
        int ip = (i + 1) % NX;

        // Explicit (RHS) part
        double adv_exp  = -(NU / 2.0) * (u[i]  - u[im]);
        double diff_exp =  (r  / 2.0) * (u[ip] - 2.0 * u[i] + u[im]);

        d[i] = u[i] + adv_exp + diff_exp;
    }

    periodic_tdma(NX, a_s, b_d, c_s, d, unew);
    free(d);
}

// ═══════════════════════════════════════════════════════════════
// Write solution to file
// ═══════════════════════════════════════════════════════════════
void write_output(double *u, double t, const char *scheme, int step)
{
    char filename[100];
    sprintf(filename, "Outputs/%s_t%d.dat", scheme, step);
    FILE *fp = fopen(filename, "w");
    for (int i = 0; i < NX; i++)
        fprintf(fp, "%lf %lf\n", i * dx, u[i]);
    fclose(fp);
}

// ═══════════════════════════════════════════════════════════════
// Run one scheme for full simulation
// ═══════════════════════════════════════════════════════════════
void run_scheme(const char *name,
                void (*step_fn)(double *, double *))
{
    double *u    = alloc_1d(NX);
    double *unew = alloc_1d(NX);

    initialize(u);

    double t = 0.0;
    int nt   = (int)round(TFINAL / dt);

    // Output times
    double out_times[5] = {0.0, 0.125, 0.25, 0.375, 0.5};
    int    out_idx = 0;

    for (int n = 0; n <= nt; n++)
    {
        // Check output
        if (out_idx < 5 && fabs(t - out_times[out_idx]) < dt / 2.0)
        {
            write_output(u, t, name, out_idx);
            out_idx++;
        }

        step_fn(u, unew);

        // Swap pointers
        double *tmp = u;
        u    = unew;
        unew = tmp;

        t += dt;
    }

    // L2 error at T
    double L2 = compute_L2(u, TFINAL);
    printf("Scheme: %-10s  L2 Error = %e\n", name, L2);

    

    free(u);
    free(unew);
}

// ═══════════════════════════════════════════════════════════════
// Main
// ═══════════════════════════════════════════════════════════════
int main()
{
    dx = LX / NX;
    dt = NU * dx / C_ADV;
    r  = KAPPA * dt / (dx * dx);


    run_scheme("FTCS_UW", ftcs_uw_step);
    run_scheme("BTCS_UW", btcs_uw_step);
    run_scheme("CN",      cn_step);

    return 0;
}