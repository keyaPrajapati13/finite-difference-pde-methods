#include <stdio.h>
#include <math.h>
#include <sys/stat.h>

/* -------- PARAMETERS -------- */
#define NX 50
#define NY 50
#define XMIN 0.0
#define XMAX 1.0
#define YMIN 0.0
#define YMAX 1.0

#define C 1.0
#define TFINAL 0.5

/* Roll 12 */
#define NU 1.0

/* -------- PERIODIC INDEX -------- */
int periodic(int i, int n)
{
    if (i < 0)
        return i + n;
    if (i >= n)
        return i - n;
    return i;
}

/* -------- INITIAL CONDITION (Gaussian) -------- */
double initial_condition(double x, double y)
{
    return exp(-80.0 * ((x - 0.25) * (x - 0.25) + (y - 0.25) * (y - 0.25)));
}

/* -------- FTBS SCHEME -------- */
void ftbs_step(double u[NX][NY], double u_new[NX][NY])
{
    int i, j;

    for (i = 0; i < NX; i++)
    {
        for (j = 0; j < NY; j++)
        {
            int im = periodic(i - 1, NX);
            int jm = periodic(j - 1, NY);

            u_new[i][j] = u[i][j] - NU * (u[i][j] - u[im][j]) - NU * (u[i][j] - u[i][jm]);
        }
    }
}

/* -------- LAX-FRIEDRICHS -------- */
void lax_step(double u[NX][NY], double u_new[NX][NY])
{
    int i, j;

    for (i = 0; i < NX; i++)
    {
        for (j = 0; j < NY; j++)
        {
            int ip = periodic(i + 1, NX);
            int im = periodic(i - 1, NX);
            int jp = periodic(j + 1, NY);
            int jm = periodic(j - 1, NY);

            u_new[i][j] =
                0.25 * (u[ip][j] + u[im][j] + u[i][jp] + u[i][jm]) - 0.5 * NU * (u[ip][j] - u[im][j]) - 0.5 * NU * (u[i][jp] - u[i][jm]);
        }
    }
}

/* -------- WRITE OUTPUT -------- */
void write_output(char *filename, double x[NX], double y[NY], double u[NX][NY])
{
    FILE *fp;
    int i, j;

    char filepath[100];
    sprintf(filepath, "Outputs/%s", filename);

    fp = fopen(filepath, "w");

    if (fp == NULL)
    {
        perror("Error opening file");
        return;
    }

    for (i = 0; i < NX; i++)
    {
        for (j = 0; j < NY; j++)
        {
            fprintf(fp, "%f %f %f\n", x[i], y[j], u[i][j]);
        }
        fprintf(fp, "\n");
    }

    fclose(fp);
}

double compute_L2_error(double x[NX], double y[NY], double u[NX][NY])
{
    int i, j;
    double error = 0.0;

    double dx = (XMAX - XMIN) / NX;
    double dy = (YMAX - YMIN) / NY;

    for (i = 0; i < NX; i++)
    {
        for (j = 0; j < NY; j++)
        {
            /* exact solution using periodic shift */
            double xt = x[i] - C * TFINAL;
            double yt = y[j] - C * TFINAL;

            xt = xt - floor(xt); /* periodic wrap */
            yt = yt - floor(yt);

            double u_exact = exp(-80.0 * ((xt - 0.25) * (xt - 0.25) +
                                          (yt - 0.25) * (yt - 0.25)));

            error += pow(u[i][j] - u_exact, 2);
        }
    }

    error = sqrt(dx * dy * error);

    return error;
}

/* -------- MAIN -------- */
int main()
{
    int i, j, n;

    double dx, dy, dt;
    double x[NX], y[NY];

    double u_ftbs[NX][NY], u_new_ftbs[NX][NY];
    double u_lax[NX][NY], u_new_lax[NX][NY];

    dx = (XMAX - XMIN) / NX;
    dy = (YMAX - YMIN) / NY;
    dt = NU * dx / C;

    int nsteps = (int)(TFINAL / dt);

    /* output step numbers */
    int step_0125 = (int)(0.125 / dt);
    int step_025 = (int)(0.25 / dt);
    int step_0375 = (int)(0.375 / dt);
    int step_05 = (int)(0.5 / dt);

    /* create grid */
    for (i = 0; i < NX; i++)
        x[i] = XMIN + i * dx;

    for (j = 0; j < NY; j++)
        y[j] = YMIN + j * dy;

    /* initial condition */
    for (i = 0; i < NX; i++)
    {
        for (j = 0; j < NY; j++)
        {
            u_ftbs[i][j] = initial_condition(x[i], y[j]);
            u_lax[i][j] = u_ftbs[i][j];
        }
    }

    /* initial output */
    write_output("FTBS_t0.dat", x, y, u_ftbs);
    write_output("Lax_t0.dat", x, y, u_lax);

    /* -------- TIME LOOP -------- */
    for (n = 1; n <= nsteps; n++)
    {
        ftbs_step(u_ftbs, u_new_ftbs);
        lax_step(u_lax, u_new_lax);

        for (i = 0; i < NX; i++)
        {
            for (j = 0; j < NY; j++)
            {
                u_ftbs[i][j] = u_new_ftbs[i][j];
                u_lax[i][j] = u_new_lax[i][j];
            }
        }

        /* -------- OUTPUT -------- */

        if (n == step_0125)
        {
            write_output("FTBS_t0125.dat", x, y, u_ftbs);
            write_output("Lax_t0125.dat", x, y, u_lax);
        }

        if (n == step_025)
        {
            write_output("FTBS_t025.dat", x, y, u_ftbs);
            write_output("Lax_t025.dat", x, y, u_lax);
        }

        if (n == step_0375)
        {
            write_output("FTBS_t0375.dat", x, y, u_ftbs);
            write_output("Lax_t0375.dat", x, y, u_lax);
        }

        if (n == step_05)
        {
            write_output("FTBS_t0500.dat", x, y, u_ftbs);
            write_output("Lax_t0500.dat", x, y, u_lax);
        }
    }

    double L2_ftbs = compute_L2_error(x, y, u_ftbs);
    double L2_lax = compute_L2_error(x, y, u_lax);

    printf("L2 error (FTBS) at t = %f : %e\n", TFINAL, L2_ftbs);
    printf("L2 error (Lax-Friedrichs) at t = %f : %e\n", TFINAL, L2_lax);

    return 0;
}