#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#define NX 200
#define PI 3.141592653589793

//--------------------------------------------
// Flux function: f(u) = u^2 / 2
//--------------------------------------------
double flux(double u) {
    return 0.5 * u * u;
}

//--------------------------------------------
// Lax-Friedrichs update (one time step)
//--------------------------------------------
void lax_friedrichs(double *u, double *u_new, double dx, double dt) {
    for (int i = 0; i < NX; i++) {
        int ip = (i + 1) % NX;           // periodic i+1
        int im = (i - 1 + NX) % NX;     // periodic i-1

        u_new[i] = 0.5 * (u[ip] + u[im])
                 - (dt / (2.0 * dx)) * (flux(u[ip]) - flux(u[im]));
    }
}

//--------------------------------------------
// Write output to file
//--------------------------------------------
void write_output(const char *filename, double *u, double dx) {
    FILE *fp = fopen(filename, "w");
    if (fp == NULL) {
        printf("Error opening file %s\n", filename);
        return;
    }

    for (int i = 0; i < NX; i++) {
        double x = i * dx;
        fprintf(fp, "%lf %lf\n", x, u[i]);
    }

    fclose(fp);
}

//--------------------------------------------
// Main
//--------------------------------------------
int main() {
    double A = 0.85;  //Roll NO:12

    double dx = 1.0 / NX;
    double dt = 0.8 * dx / A;

    double t_star = 1.0 / (2.0 * PI * A);
    double T = 1.5 * t_star;

    printf("t* = %lf\n", t_star);
    printf("T  = %lf\n", T);

    double *u = (double *)malloc(NX * sizeof(double));
    double *u_new = (double *)malloc(NX * sizeof(double));

    //----------------------------------------
    // Initial condition
    //----------------------------------------
    for (int i = 0; i < NX; i++) {
        double x = i * dx;
        u[i] = A * sin(2.0 * PI * x);
    }

    //----------------------------------------
    // Output initial condition
    //----------------------------------------
    write_output("Outputs/t0.dat", u, dx);

    //----------------------------------------
    // Time stepping
    //----------------------------------------
    double t = 0.0;
    int saved_05 = 0, saved_1 = 0, saved_T = 0;

    while (t < T) {
        lax_friedrichs(u, u_new, dx, dt);

        // copy u_new → u
        for (int i = 0; i < NX; i++) {
            u[i] = u_new[i];
        }

        t += dt;

        // Save at required times
        if (!saved_05 && t >= 0.5 * t_star) {
            write_output("Outputs/t_half_tstar.dat", u, dx);
            saved_05 = 1;
        }

        if (!saved_1 && t >= t_star) {
            write_output("Outputs/t_tstar.dat", u, dx);
            saved_1 = 1;
        }

        if (!saved_T && t >= T) {
            write_output("Outputs/t_T.dat", u, dx);
            saved_T = 1;
        }
    }

    //----------------------------------------
    // Cleanup
    //----------------------------------------
    free(u);
    free(u_new);

    return 0;
}