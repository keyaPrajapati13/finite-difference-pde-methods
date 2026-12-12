#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#define NX 50
#define NY 50
#define LX 1.0
#define LY 1.0
#define TFINAL 0.2

double dx = LX / NX;
double dy = LY / NY;

// Roll No 12
double kappa0 = 0.25;
double beta = 0.2;

double dt;

//---------------------------------------------
// Allocate 2D array
//---------------------------------------------
double **alloc_2d(int nx, int ny)
{
    double **arr = (double **)malloc(nx * sizeof(double *));
    for (int i = 0; i < nx; i++)
        arr[i] = (double *)malloc(ny * sizeof(double));
    return arr;
}

//---------------------------------------------
// Free 2D array
//---------------------------------------------
void free_2d(double **arr, int nx)
{
    for (int i = 0; i < nx; i++)
        free(arr[i]);
    free(arr);
}

//---------------------------------------------
// Diffusivity function
//---------------------------------------------
double k_func(double x, double y)
{
    return kappa0 * (1.0 + beta * sin(M_PI * x) * sin(M_PI * y));
}

//---------------------------------------------
// Initialize u(x,y,0)
//---------------------------------------------
void initialize(double **u)
{
    for (int i = 0; i <= NX; i++)
    {
        for (int j = 0; j <= NY; j++)
        {
            double x = i * dx;
            double y = j * dy;
            u[i][j] = sin(M_PI * x) * sin(M_PI * y);
        }
    }
}

//---------------------------------------------
// Apply Dirichlet BC: u = 0
//---------------------------------------------
void apply_bc(double **u)
{
    for (int i = 0; i <= NX; i++)
    {
        u[i][0] = 0.0;
        u[i][NY] = 0.0;
    }
    for (int j = 0; j <= NY; j++)
    {
        u[0][j] = 0.0;
        u[NX][j] = 0.0;
    }
}

//---------------------------------------------
// TDMA Solver
//---------------------------------------------
void tdma(int n, double *a, double *b, double *c, double *d, double *x)
{
    double *c_star = (double *)malloc(n * sizeof(double));
    double *d_star = (double *)malloc(n * sizeof(double));

    c_star[0] = c[0] / b[0];
    d_star[0] = d[0] / b[0];

    for (int i = 1; i < n; i++)
    {
        double m = b[i] - a[i] * c_star[i - 1];
        c_star[i] = c[i] / m;
        d_star[i] = (d[i] - a[i] * d_star[i - 1]) / m;
    }

    x[n - 1] = d_star[n - 1];
    for (int i = n - 2; i >= 0; i--)
        x[i] = d_star[i] - c_star[i] * x[i + 1];

    free(c_star);
    free(d_star);
}

//---------------------------------------------
// X-Sweep
//---------------------------------------------
void x_sweep(double **u, double **uhalf)
{
    double r = dt / (2.0 * dx * dx);

    for (int j = 1; j < NY; j++)
    {
        int n = NX - 1;
        double a[n], b[n], c[n], d[n], x[n];

        for (int i = 1; i < NX; i++)
        {
            double xi = i * dx;
            double yj = j * dy;

            double k_ip = k_func((i + 0.5) * dx, yj);
            double k_im = k_func((i - 0.5) * dx, yj);

            a[i - 1] = -r * k_im;
            b[i - 1] = 1 + r * (k_ip + k_im);
            c[i - 1] = -r * k_ip;

            double k_jp = k_func(xi, (j + 0.5) * dy);
            double k_jm = k_func(xi, (j - 0.5) * dy);

            double Ly =
                (k_jp * (u[i][j + 1] - u[i][j]) -
                 k_jm * (u[i][j] - u[i][j - 1])) /
                (dy * dy);

            d[i - 1] = u[i][j] + (dt / 2.0) * Ly;
        }

        tdma(n, a, b, c, d, x);

        for (int i = 1; i < NX; i++)
            uhalf[i][j] = x[i - 1];
    }

    apply_bc(uhalf);
}

//---------------------------------------------
// Y-Sweep
//---------------------------------------------
void y_sweep(double **uhalf, double **u)
{
    double r = dt / (2.0 * dy * dy);

    for (int i = 1; i < NX; i++)
    {
        int n = NY - 1;
        double a[n], b[n], c[n], d[n], x[n];

        for (int j = 1; j < NY; j++)
        {
            double xi = i * dx;
            double yj = j * dy;

            double k_jp = k_func(xi, (j + 0.5) * dy);
            double k_jm = k_func(xi, (j - 0.5) * dy);

            a[j - 1] = -r * k_jm;
            b[j - 1] = 1 + r * (k_jp + k_jm);
            c[j - 1] = -r * k_jp;

            double k_ip = k_func((i + 0.5) * dx, yj);
            double k_im = k_func((i - 0.5) * dx, yj);

            double Lx =
                (k_ip * (uhalf[i + 1][j] - uhalf[i][j]) -
                 k_im * (uhalf[i][j] - uhalf[i - 1][j])) /
                (dx * dx);

            d[j - 1] = uhalf[i][j] + (dt / 2.0) * Lx;
        }

        tdma(n, a, b, c, d, x);

        for (int j = 1; j < NY; j++)
            u[i][j] = x[j - 1];
    }

    apply_bc(u);
}

//---------------------------------------------
// Write output to file
//---------------------------------------------
void write_output(double **u, double t, int step)
{
    char filename[100];
    sprintf(filename, "outputs/solution_%d.dat", step);
    FILE *fp = fopen(filename, "w");
    for (int i = 0; i <= NX; i++)
    {
        for (int j = 0; j <= NY; j++)
            fprintf(fp, "%lf %lf %lf\n", i * dx, j * dy, u[i][j]);
        fprintf(fp, "\n");
    }
    fclose(fp);
}

//---------------------------------------------
// Exact solution (beta = 0 case ONLY)
//---------------------------------------------
double exact(double x, double y, double t)
{
    return exp(-2.0 * M_PI * M_PI * kappa0 * t) * sin(M_PI * x) * sin(M_PI * y);
}

//---------------------------------------------
// Compute L2 error
//---------------------------------------------
double compute_L2(double **u, double t)
{
    double error = 0.0;
    for (int i = 0; i <= NX; i++)
    {
        for (int j = 0; j <= NY; j++)
        {
            double x = i * dx;
            double y = j * dy;
            double diff = u[i][j] - exact(x, y, t);
            error += diff * diff;
        }
    }
    return sqrt(error * dx * dy);
}

//---------------------------------------------
// Main
//---------------------------------------------
int main()
{
    double r0 = 0.4;
    dt = r0 * dx * dx / kappa0;

    int nt = (int)(TFINAL / dt);

    double **u     = alloc_2d(NX + 1, NY + 1);
    double **uhalf = alloc_2d(NX + 1, NY + 1);

    initialize(u);
    apply_bc(u);

    double t = 0.0;

    double t1 = TFINAL / 3.0;
    double t2 = 2.0 * TFINAL / 3.0;

    // Open max decay file
    FILE *fp_max = fopen("outputs/max_decay.dat", "w");

    //---------------------------------------------
    // SINGLE time loop — everything merged
    //---------------------------------------------
    for (int n = 0; n <= nt; n++)
    {
        // Write solution at checkpoints
        if (fabs(t - 0.0) < 1e-10)
            write_output(u, t, 0);
        if (fabs(t - t1) < dt / 2)
            write_output(u, t, 1);
        if (fabs(t - t2) < dt / 2)
            write_output(u, t, 2);
        if (fabs(t - TFINAL) < dt / 2)
            write_output(u, t, 3);

        // Track spatial maximum
        double max_u = 0.0;
        for (int i = 0; i <= NX; i++)
            for (int j = 0; j <= NY; j++)
                if (u[i][j] > max_u) max_u = u[i][j];

        fprintf(fp_max, "%e %e\n", t, max_u);

        // ADI sweeps
        x_sweep(u, uhalf);
        y_sweep(uhalf, u);

        t += dt;
    }

    fclose(fp_max);

    //---------------------------------------------
    // Compute L2 error at final time
    //---------------------------------------------
    double L2 = compute_L2(u, TFINAL);
    printf("NX = %d, L2 Error = %e\n", NX, L2);

    // FILE *fp = fopen("outputs/convergence.dat", "a");
    // fprintf(fp, "%d %e\n", NX, L2);
    // fclose(fp);

    free_2d(u,     NX + 1);
    free_2d(uhalf, NX + 1);

    return 0;
}