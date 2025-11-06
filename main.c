
#include <stdio.h>

/* ---------------------------
 * 1) DC Motor parametreleri
 * --------------------------- */
#define R   1.0     // Armatür direnci (Ohm)
#define L   0.5     // Armatür endüktansı (H)
#define Kt  0.01    // Tork sabiti (N·m/A)
#define Kb  0.01    // Geri EMK sabiti (V·s/rad)
#define J   0.01    // Atalet (kg·m^2)
#define B   0.001   // Viskoz sürtünme (N·m·s/rad)

/* Durum vektörü: x = [i, w]^T
 * i: armatür akımı (A)
 * w: açısal hız (rad/s)
 */
typedef struct {
    double i; // current
    double w; // angular speed
} State;

/* ------------------------------------------------
 * 2) Motor diferansiyel denklemleri
 *    x_dot = f(x, u, TL)
 *    di/dt = (-R*i - Kb*w + u)/L
 *    dw/dt = (-B*w + Kt*i - TL)/J
 * ------------------------------------------------ */
static void motor_derivatives(const State *x, double u, double TL, State *xdot)
{
    xdot->i = (-R * x->i - Kb * x->w + u) / L;
    xdot->w = (-B * x->w + Kt * x->i - TL) / J;
}

/* ------------------------------------------------
 * 3) RK4 adım fonksiyonu
 *    x_{k+1} = x_k + (dt/6)*(k1 + 2*k2 + 2*k3 + k4)
 * ------------------------------------------------ */
State rk4_step(State x, double u, double dt, double TL)
{
    State k1, k2, k3, k4, xtmp;

    // k1 = f(x, u)
    motor_derivatives(&x, u, TL, &k1);

    // k2 = f(x + dt/2 * k1, u)
    xtmp.i = x.i + 0.5 * dt * k1.i;
    xtmp.w = x.w + 0.5 * dt * k1.w;
    motor_derivatives(&xtmp, u, TL, &k2);

    // k3 = f(x + dt/2 * k2, u)
    xtmp.i = x.i + 0.5 * dt * k2.i;
    xtmp.w = x.w + 0.5 * dt * k2.w;
    motor_derivatives(&xtmp, u, TL, &k3);

    // k4 = f(x + dt * k3, u)
    xtmp.i = x.i + dt * k3.i;
    xtmp.w = x.w + dt * k3.w;
    motor_derivatives(&xtmp, u, TL, &k4);

    // x_{k+1}
    State xnext;
    xnext.i = x.i + (dt / 6.0) * (k1.i + 2.0 * k2.i + 2.0 * k3.i + k4.i);
    xnext.w = x.w + (dt / 6.0) * (k1.w + 2.0 * k2.w + 2.0 * k3.w + k4.w);
    return xnext;
}

/* ------------------------------------------------
 * 4) Küçük bir örnek simülasyon (sabit gerilim)
 *    Not: Burada kontrol yok; u sabit veriliyor.
 * ------------------------------------------------ */
int main(void)
{
    const double dt = 0.001;    // zaman adımı (s)
    const double T  = 0.5;      // toplam süre (s)
    const double u  = 24.0;     // uygulanan sabit gerilim (V)
    const double TL = 0.0;      // yük torku (N·m)

    State x = {0.0, 0.0};       // başlangıç: i(0)=0 A, w(0)=0 rad/s

    int steps = (int)(T / dt);
    for (int k = 0; k <= steps; ++k) {
        double t = k * dt;
        if (k % 50 == 0) { // çıktıyı biraz seyrekleştir
            printf("t=%.4f s\t i=%.6f A\t w=%.6f rad/s\n", t, x.i, x.w);
        }
        x = rk4_step(x, u, dt, TL);
    }

    return 0;
}
