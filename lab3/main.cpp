#include <iostream>
#include <vector>
#include <cmath>
#include <algorithm>
#include <iomanip>

using namespace std;

const double T = 2.5;
const int N = 1000;              // Число шагов сетки
const double h = T / N;          // Шаг интегрирования
const double U_MIN = -2.0;
const double U_MAX = 2.0;
const double X1_LIMIT = 0.8;

// projection [-2, 2]
double project(double val)
{
    return max(U_MIN, min(U_MAX, val));
}

// max(0, x1 - 0.8)
double penalty_pos(double x1)
{
    return max(0.0, x1 - X1_LIMIT);
}

// PK4
void integrate_forward(const vector<double>& u, vector<double>& x1, vector<double>& x2) {
    x1[0] = 0.0;
    x2[0] = 0.0;

    for (int i = 0; i < N; ++i) {
        double u_curr = u[i];
        double u_next = u[i + 1];
        double u_mid  = 0.5 * (u_curr + u_next);

        double y1 = x1[i];
        double y2 = x2[i];

        // k1
        double k1_1 = y2;
        double k1_2 = -sin(y1) + u_curr;

        // k2
        double k2_1 = y2 + 0.5 * h * k1_2;
        double k2_2 = -sin(y1 + 0.5 * h * k1_1) + u_mid;

        // k3
        double k3_1 = y2 + 0.5 * h * k2_2;
        double k3_2 = -sin(y1 + 0.5 * h * k2_1) + u_mid;

        // k4
        double k4_1 = y2 + h * k3_2;
        double k4_2 = -sin(y1 + h * k3_1) + u_next;

        x1[i + 1] = y1 + (h / 6.0) * (k1_1 + 2.0 * k2_1 + 2.0 * k3_1 + k4_1);
        x2[i + 1] = y2 + (h / 6.0) * (k1_2 + 2.0 * k2_2 + 2.0 * k3_2 + k4_2);
    }
}

// вычисление значения штрафного функционала J_rho методом трапеций
double compute_functional(const vector<double>& u, const vector<double>& x1, const vector<double>& x2, double rho)
{
    double integral = 0.0;

    for (int i = 0; i < N; ++i) {
        double p_curr = penalty_pos(x1[i]);
        double p_next = penalty_pos(x1[i + 1]);

        double f_curr = 0.5 * u[i] * u[i] + rho * p_curr * p_curr;
        double f_next = 0.5 * u[i + 1] * u[i + 1] + rho * p_next * p_next;

        integral += 0.5 * h * (f_curr + f_next);
    }

    double term_penalty = rho * (x1[N] * x1[N] + x2[N] * x2[N]);
    return integral + term_penalty;
}

void integrate_backward(const vector<double>& x1, const vector<double>& x2, double rho, vector<double>& psi1, vector<double>& psi2) {
    // условия трансверсальности на правом конце t = 2.5
    psi1[N] = -2.0 * rho * x1[N];
    psi2[N] = -2.0 * rho * x2[N];

    for (int i = N; i > 0; --i) {
        double x1_curr = x1[i];
        double x1_prev = x1[i - 1];
        double x1_mid  = 0.5 * (x1_curr + x1_prev);

        double p1 = psi1[i];
        double p2 = psi2[i];

        // Правые части сопряжённой системы:
        // d(psi1)/dt = psi2 * cos(x1) + 2 * rho * max(0, x1 - 0.8)
        // d(psi2)/dt = -psi1
        // Идём назад с шагом -h

        // k1 (в точке t_i)
        double k1_1 = p2 * cos(x1_curr) + 2.0 * rho * penalty_pos(x1_curr);
        double k1_2 = -p1;

        // k2 (в точке t_i - h/2)
        double p1_2 = p1 - 0.5 * h * k1_1;
        double p2_2 = p2 - 0.5 * h * k1_2;
        double k2_1 = p2_2 * cos(x1_mid) + 2.0 * rho * penalty_pos(x1_mid);
        double k2_2 = -p1_2;

        // k3 (в точке t_i - h/2)
        double p1_3 = p1 - 0.5 * h * k2_1;
        double p2_3 = p2 - 0.5 * h * k2_2;
        double k3_1 = p2_3 * cos(x1_mid) + 2.0 * rho * penalty_pos(x1_mid);
        double k3_2 = -p1_3;

        // k4 (в точке t_{i-1})
        double p1_4 = p1 - h * k3_1;
        double p2_4 = p2 - h * k3_2;
        double k4_1 = p2_4 * cos(x1_prev) + 2.0 * rho * penalty_pos(x1_prev);
        double k4_2 = -p1_4;

        psi1[i - 1] = p1 - (h / 6.0) * (k1_1 + 2.0 * k2_1 + 2.0 * k3_1 + k4_1);
        psi2[i - 1] = p2 - (h / 6.0) * (k1_2 + 2.0 * k2_2 + 2.0 * k3_2 + k4_2);
    }
}

// Вычисление L2-нормы проекционного градиента
double compute_proj_grad_norm(const vector<double>& u, const vector<double>& grad) {
    double sum_sq = 0.0;

    for (int i = 0; i <= N; ++i) {
        double g_proj = u[i] - project(u[i] - grad[i]);
        double weight = (i == 0 || i == N) ? 0.5 * h : h;
        sum_sq += weight * g_proj * g_proj;
    }

    return sqrt(sum_sq);
}

int main() {
    // Начальное приближение u^(0)(t) = 0 (по условию)
    // Для проверки нетривиальной сходимости можно задать, например: u[i] = 1.5 * sin(M_PI * i * h / T);
    vector<double> u(N + 1, 1.8);

    vector<double> x1(N + 1), x2(N + 1);
    vector<double> psi1(N + 1), psi2(N + 1);
    vector<double> grad(N + 1);

    double rho = 10.0; // Начальный коэффициент штрафа rho_0 = 10
    int outer_iter = 0;

    cout << fixed << setprecision(7);
    cout << "Старт метода интегральных штрафов\n";
    cout << "----------------------------------------------------------------------------------\n";

    while (true) {
        outer_iter++;
        double alpha = 1.0; // Начальный шаг градиентного спуска
        int inner_iter = 0;
        double grad_norm = 0.0;

        // Внутренний цикл: минимизация J_rho методом проекции градиента
        while (inner_iter < 5000) {
            inner_iter++;

            // 1. Прямой проход
            integrate_forward(u, x1, x2);
            double J_curr = compute_functional(u, x1, x2, rho);

            // 2. Обратный проход (сопряжённая система)
            integrate_backward(x1, x2, rho, psi1, psi2);

            // 3. Вычисление градиента: grad J_rho = u - psi2
            for (int i = 0; i <= N; ++i) {
                grad[i] = u[i] - psi2[i];
            }

            grad_norm = compute_proj_grad_norm(u, grad);
            if (grad_norm < 1e-5) {
                break; // Внутренний критерий остановки достигнут
            }

            // 4. Шаг с проекцией и адаптивным подбором длины шага (дробление Армихо)
            vector<double> u_next(N + 1);
            vector<double> x1_next(N + 1), x2_next(N + 1);
            bool step_accepted = false;

            while (alpha > 1e-12) {
                double dir_deriv = 0.0;
                for (int i = 0; i <= N; ++i) {
                    u_next[i] = project(u[i] - alpha * grad[i]);
                    double diff = u_next[i] - u[i];
                    double weight = (i == 0 || i == N) ? 0.5 * h : h;
                    dir_deriv += weight * grad[i] * diff;
                }

                integrate_forward(u_next, x1_next, x2_next);
                double J_next = compute_functional(u_next, x1_next, x2_next, rho);

                // Условие достаточного убывания Армихо
                if (J_next <= J_curr + 1e-4 * dir_deriv) {
                    u = u_next;
                    step_accepted = true;
                    alpha = min(2.0, alpha * 1.2); // Плавно увеличиваем шаг при успехе
                    break;
                }
                alpha *= 0.5; // Дробим шаг при неудаче
            }

            if (!step_accepted) {
                break;
            }
        }

        // Пересчёт траектории для проверки критериев остановки внешнего цикла
        integrate_forward(u, x1, x2);

        double max_phase_viol = -1e9;
        for (int i = 0; i <= N; ++i) {
            max_phase_viol = max(max_phase_viol, x1[i] - X1_LIMIT);
        }
        double term_norm = sqrt(x1[N] * x1[N] + x2[N] * x2[N]);

        // Вычисление чистого целевого функционала J (без штрафов)
        double J_pure = 0.0;
        for (int i = 0; i < N; ++i) {
            J_pure += 0.5 * h * (0.5 * u[i] * u[i] + 0.5 * u[i + 1] * u[i + 1]);
        }

        cout << "Внеш. итер: " << outer_iter
             << " | rho: " << setw(8) << rho
             << " | Внутр. итер: " << setw(4) << inner_iter
             << " | J: " << J_pure
             << " | max(x1-0.8): " << max_phase_viol
             << " | ||x(T)||: " << term_norm
             << " | ||grad||: " << grad_norm << "\n";
        // Проверка общего критерия остановки
        if (max_phase_viol <= 1e-3 && term_norm < 1e-4 && grad_norm < 1e-5) {
            cout << "----------------------------------------------------------------------------------\n";
            cout << "Критерий остановки выполнен!\n";
            cout << "Итоговое значение функционала J = " << J_pure << "\n";
            cout << "Конечное состояние: x1(2.5) = " << x1[N] << ", x2(2.5) = " << x2[N] << "\n";
            break;
        }

        // Увеличиваем коэффициент штрафа: rho_{m+1} = 8 * rho_m
        rho *= 8.0;

        if (rho > 1e12) {
            cout << "Достигнут предел роста штрафного коэффициента.\n";
            break;
        }
    }
}
