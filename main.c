
#include <stdio.h>

// Motor parametreleri
#define J 0.01
#define b 0.1
#define Kt 0.01
#define Ke 0.01
#define R 1.0
#define L 0.5

// Uygulanan sabit gerilim
#define V 24.0

// Motor diferansiyel denklemleri
void motor_model(double t, double w, double i, double *dw, double *di)
{
    *dw = (Kt * i - b * w) / J;
    *di = (V - R * i - Ke * w) / L;
}

// RK4 adım fonksiyonu
void rk4_step(double *w, double *i, double t, double h)
{
    double k1_w, k1_i;
    double k2_w, k2_i;
    double k3_w, k3_i;
    double k4_w, k4_i;

    motor_model(t, *w, *i, &k1_w, &k1_i);
    motor_model(t + h/2, *w + h*k1_w/2, *i + h*k1_i/2, &k2_w, &k2_i);
    motor_model(t + h/2, *w + h*k2_w/2, *i + h*k2_i/2, &k3_w, &k3_i);
    motor_model(t + h, *w + h*k3_w, *i + h*k3_i, &k4_w, &k4_i);

    *w += (h/6.0)*(k1_w + 2*k2_w + 2*k3_w + k4_w);
    *i += (h/6.0)*(k1_i + 2*k2_i + 2*k3_i + k4_i);
}

int main()
{
    double w = 0.0; // Başlangıç açısal hız
    double i = 0.0; // Başlangıç akımı
    double t = 0.0;
    double h = 0.001; // Zaman adımı

    printf("t\t\tomega(rad/s)\tcurrent(A)\n");
    for(int step = 0; step < 5000; step++)
    {
        printf("%.4f\t\t%.4f\t\t%.4f\n", t, w, i);
        rk4_step(&w, &i, t, h);
        t += h;
    }

    return 0;
}
