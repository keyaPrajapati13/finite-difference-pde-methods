#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

// ─── Parameters ───────────────────────────────────────────────
#define NX 100
#define LX 1.0
#define TFINAL 0.5
#define C_ADV 1.0
#define PE 200
#define KAPPA (1.0 / PE)
#define NU 0.5

double dx = LX / NX;
double dt;
double r;

// ─── Allocate 1D array ─────────────────────────────────────────
double *alloc_1d(int n)
{
    return (double *)calloc(n, sizeof(double));
}

// ─── Initial condition ─────────────────────────────────────────
void initialize(double *u)
{
    for (int i = 0; i < NX; i++)
    {
        double x = i * dx;
        u[i] = sin(2.0 * M_PI * x);
    }
}

// ─── Exact solution ────────────────────────────────────────────
double exact(double x, double t)
{
    return exp(-4.0 * M_PI * M_PI * KAPPA * t) *
           sin(2.0 * M_PI * (x - C_ADV * t));
}

// ─── L2 error ──────────────────────────────────────────────────
double compute_L2(double *u, double t)
{
    double err = 0.0;
    for (int i = 0; i < NX; i++)
    {
        double x = i * dx;
        double diff = u[i] - exact(x, t);
        err += diff * diff;
    }
    return sqrt(dx * err);
}

// ═══════════════════════════════════════════════════════════════
// Periodic TDMA (Sherman-Morrison)
// ═══════════════════════════════════════════════════════════════
void periodic_tdma(int n,
                   double a_sub,
                   double b_diag,
                   double c_sup,
                   double *d,
                   double *x)
{
    double gamma = -b_diag;
    double b0 = b_diag - gamma;
    double bn1 = b_diag - a_sub * c_sup / gamma;

    double *alpha = alloc_1d(n);
    double *beta = alloc_1d(n);
    double *y = alloc_1d(n);
    double *alpha2 = alloc_1d(n);
    double *beta2 = alloc_1d(n);
    double *z = alloc_1d(n);
    double *d2 = alloc_1d(n);

    // ── Solve A'y = d ─────────────────────────────────────────
    alpha[0] = c_sup / b0;
    beta[0] = d[0] / b0;

    for (int i = 1; i < n - 1; i++)
    {
        double m = b_diag - a_sub * alpha[i - 1];
        alpha[i] = c_sup / m;
        beta[i] = (d[i] - a_sub * beta[i - 1]) / m;
    }
    {
        double m = bn1 - a_sub * alpha[n - 2];
        beta[n - 1] = (d[n - 1] - a_sub * beta[n - 2]) / m;
        alpha[n - 1] = 0.0;
    }

    y[n - 1] = beta[n - 1];
    for (int i = n - 2; i >= 0; i--)
        y[i] = beta[i] - alpha[i] * y[i + 1];

    // ── Solve A'z = u_vec ─────────────────────────────────────
    d2[0] = gamma;
    d2[n - 1] = a_sub;
    for (int i = 1; i < n - 1; i++)
        d2[i] = 0.0;

    alpha2[0] = c_sup / b0;
    beta2[0] = d2[0] / b0;

    for (int i = 1; i < n - 1; i++)
    {
        double m = b_diag - a_sub * alpha2[i - 1];
        alpha2[i] = c_sup / m;
        beta2[i] = (d2[i] - a_sub * beta2[i - 1]) / m;
    }
    {
        double m = bn1 - a_sub * alpha2[n - 2];
        beta2[n - 1] = (d2[n - 1] - a_sub * beta2[n - 2]) / m;
        alpha2[n - 1] = 0.0;
    }

    z[n - 1] = beta2[n - 1];
    for (int i = n - 2; i >= 0; i--)
        z[i] = beta2[i] - alpha2[i] * z[i + 1];

    // ── Sherman-Morrison correction ───────────────────────────
    double vTy = y[0] + (c_sup / gamma) * y[n - 1];
    double vTz = z[0] + (c_sup / gamma) * z[n - 1];

    double factor = vTy / (1.0 + vTz);
    for (int i = 0; i < n; i++)
        x[i] = y[i] - factor * z[i];

    free(alpha);
    free(beta);
    free(y);
    free(alpha2);
    free(beta2);
    free(z);
    free(d2);
}

// ═══════════════════════════════════════════════════════════════
// CN Step
// ═══════════════════════════════════════════════════════════════
void cn_step(double *u, double *unew)
{
    double a_s = -(NU + r) / 2.0;
    double b_d = 1.0 + (NU + 2.0 * r) / 2.0;
    double c_s = -r / 2.0;

    double *d = alloc_1d(NX);

    for (int i = 0; i < NX; i++)
    {
        int im = (i - 1 + NX) % NX;
        int ip = (i + 1) % NX;

        double adv_exp = -(NU / 2.0) * (u[i] - u[im]);
        double diff_exp = (r / 2.0) * (u[ip] - 2.0 * u[i] + u[im]);

        d[i] = u[i] + adv_exp + diff_exp;
    }

    periodic_tdma(NX, a_s, b_d, c_s, d, unew);
    free(d);
}

// ─── Write output ──────────────────────────────────────────────
void write_output(double *u, double t, int step)
{
    char filename[100];
    sprintf(filename, "outputs/transient_t%d.dat", step);
    FILE *fp = fopen(filename, "w");
    for (int i = 0; i < NX; i++)
        fprintf(fp, "%.6f %.10f\n", i * dx, u[i]);
    fclose(fp);
}

// ─── Main ──────────────────────────────────────────────────────
int main()
{
    dt = NU * dx / C_ADV;
    r = KAPPA * dt / (dx * dx);

    double *u = alloc_1d(NX);
    double *unew = alloc_1d(NX);

    initialize(u);

    double t = 0.0;
    int nt = (int)round(TFINAL / dt);

    double out_times[5] = {0.0, 0.125, 0.25, 0.375, 0.5};
    int out_idx = 0;

    for (int n = 0; n <= nt; n++)
    {
        // Check output times
        if (out_idx < 5 && fabs(t - out_times[out_idx]) < dt / 2.0)
        {
            write_output(u, t, out_idx);
            out_idx++;
        }

        cn_step(u, unew);

        double *tmp = u;
        u = unew;
        unew = tmp;

        t += dt;
    }

    double L2 = compute_L2(u, TFINAL);

    // // ─── L2 error at T for different N ────────────────────────────────────────────
    // printf("N = %d, dx = %.6f, L2 = %e\n", NX, dx, L2);

    // // Save with N in filename
    // char fname_err[100];
    // sprintf(fname_err, "outputs/space_error_%d.dat", NX);
    // FILE *fp_err = fopen(fname_err, "w");
    // fprintf(fp_err, "%d %.6f %e\n", NX, dx, L2);
    // fclose(fp_err);

    // ─── L2 error at T for different NU ────────────────────────────────────────────
    // printf("N = %d, nu = %.2f, dt = %.6f, L2 = %e\n", NX, NU, dt, L2);

    // // Save with nu in filename (e.g. time_error_050 for nu=0.50)
    // char fname_err[100];
    // int nu_int = (int)round(NU * 100);
    // sprintf(fname_err, "outputs/time_error_%03d.dat", nu_int);
    // FILE *fp_err = fopen(fname_err, "w");
    // fprintf(fp_err, "%.2f %.6f %e\n", NU, dt, L2);
    // fclose(fp_err);
    
    // ─── L2 error at T for different PE ────────────────────────────────────────────
    // printf("N = %d, Pe = %.2f, dt = %.6f, dx=%.6f, L2 = %e\n", NX, PE, dt,dx, L2);


    free(u);
    free(unew);

    return 0;
}