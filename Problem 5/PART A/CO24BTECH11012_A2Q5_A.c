#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

// ─── Parameters ───────────────────────────────────────────────
#define N     50
#define LX    1.0
#define C_ADV 1.0
#define PE    200.0 //Roll No=12
#define KAPPA (1.0 / PE)

double dx = LX / N;

// ─── Allocate 1D array ─────────────────────────────────────────
double *alloc_1d(int n)
{
    return (double *)calloc(n, sizeof(double));
}

// ─── Exact solution ────────────────────────────────────────────
double exact_ss(double x)
{
    return (exp(PE * x) - 1.0) / (exp(PE) - 1.0);
}

// ─── TDMA Solver (standard, non-periodic) ─────────────────────
// Solves: a[i]*u[i-1] + b[i]*u[i] + c[i]*u[i+1] = d[i]
void tdma(int n,
          double *a, double *b, double *c, double *d,
          double *x)
{
    double *c_star = alloc_1d(n);
    double *d_star = alloc_1d(n);

    c_star[0] = c[0] / b[0];
    d_star[0] = d[0] / b[0];

    for (int i = 1; i < n; i++)
    {
        double m  = b[i] - a[i] * c_star[i - 1];
        c_star[i] = c[i] / m;
        d_star[i] = (d[i] - a[i] * d_star[i - 1]) / m;
    }

    x[n - 1] = d_star[n - 1];
    for (int i = n - 2; i >= 0; i--)
        x[i] = d_star[i] - c_star[i] * x[i + 1];

    free(c_star);
    free(d_star);
}

// ═══════════════════════════════════════════════════════════════
// Scheme (i): Central Differences for u_x
//
// c*(u[i+1] - u[i-1])/(2dx) = kappa*(u[i+1] - 2u[i] + u[i-1])/dx^2
//
// Rearranged:
// u[i-1]*(-kappa/dx^2 - c/(2dx))
// + u[i]*(2*kappa/dx^2)
// + u[i+1]*(-kappa/dx^2 + c/(2dx)) = 0
// ═══════════════════════════════════════════════════════════════
void solve_central(double *u_out)
{
    int n_int = N - 1;  // interior points: i = 1 to N-1

    double *a = alloc_1d(n_int);
    double *b = alloc_1d(n_int);
    double *c = alloc_1d(n_int);
    double *d = alloc_1d(n_int);
    double *x = alloc_1d(n_int);

    double r  = KAPPA / (dx * dx);
    double s  = C_ADV / (2.0 * dx);

    for (int i = 0; i < n_int; i++)
    {
        a[i] = -r - s;       // coefficient of u[i-1]
        b[i] =  2.0 * r;     // coefficient of u[i]
        c[i] = -r + s;       // coefficient of u[i+1]
        d[i] =  0.0;
    }

    // Apply Dirichlet BCs: u(0)=0, u(1)=1
    // i=0 (first interior): a[0]*u[0] goes to RHS
    d[0]       -= a[0] * 0.0;   // u(0) = 0
    // i=n_int-1 (last interior): c[n-1]*u[N] goes to RHS
    d[n_int-1] -= c[n_int-1] * 1.0;  // u(1) = 1

    tdma(n_int, a, b, c, d, x);

    // Fill output (including boundary points)
    u_out[0] = 0.0;
    for (int i = 1; i < N; i++)
        u_out[i] = x[i - 1];
    u_out[N] = 1.0;

    free(a); free(b); free(c); free(d); free(x);
}

// ═══════════════════════════════════════════════════════════════
// Scheme (ii): Upwind Differences for u_x
//
// c*(u[i] - u[i-1])/dx = kappa*(u[i+1] - 2u[i] + u[i-1])/dx^2
//
// Rearranged:
// u[i-1]*(-kappa/dx^2 - c/dx)
// + u[i]*(2*kappa/dx^2 + c/dx)
// + u[i+1]*(-kappa/dx^2) = 0
// ═══════════════════════════════════════════════════════════════
void solve_upwind(double *u_out)
{
    int n_int = N - 1;

    double *a = alloc_1d(n_int);
    double *b = alloc_1d(n_int);
    double *c = alloc_1d(n_int);
    double *d = alloc_1d(n_int);
    double *x = alloc_1d(n_int);

    double r = KAPPA / (dx * dx);
    double s = C_ADV / dx;

    for (int i = 0; i < n_int; i++)
    {
        a[i] = -r - s;       // coefficient of u[i-1]
        b[i] =  2.0*r + s;   // coefficient of u[i]
        c[i] = -r;           // coefficient of u[i+1]
        d[i] =  0.0;
    }

    // Apply Dirichlet BCs
    d[0]       -= a[0] * 0.0;
    d[n_int-1] -= c[n_int-1] * 1.0;

    tdma(n_int, a, b, c, d, x);

    u_out[0] = 0.0;
    for (int i = 1; i < N; i++)
        u_out[i] = x[i - 1];
    u_out[N] = 1.0;

    free(a); free(b); free(c); free(d); free(x);
}

// ─── Write output ──────────────────────────────────────────────
void write_output(double *u, const char *filename)
{
    FILE *fp = fopen(filename, "w");
    for (int i = 0; i <= N; i++)
        fprintf(fp, "%.6f %.10f\n", i * dx, u[i]);
    fclose(fp);
}

// ─── Main ──────────────────────────────────────────────────────
int main()
{
    double *u_central = alloc_1d(N + 1);
    double *u_upwind  = alloc_1d(N + 1);
    double *u_exact   = alloc_1d(N + 1);

    // Solve both schemes
    solve_central(u_central);
    solve_upwind(u_upwind);

    // Compute exact solution
    for (int i = 0; i <= N; i++)
        u_exact[i] = exact_ss(i * dx);

    // Write outputs
    write_output(u_central, "Outputs/central.dat");
    write_output(u_upwind,  "Outputs/upwind.dat");
    write_output(u_exact,   "Outputs/exact_ss.dat");

        // ─── L_inf error ──────────────────────────────────────────
    double l_inf = 0.0;
    for (int i = 0; i <= N; i++)
    {
        double diff = fabs(u_upwind[i] - u_exact[i]);
        if (diff > l_inf) l_inf = diff;
    }

    printf("N = %d, dx = %.6f, L_inf = %e\n", N, dx, l_inf);

    free(u_central);
    free(u_upwind);
    free(u_exact);

    return 0;
}