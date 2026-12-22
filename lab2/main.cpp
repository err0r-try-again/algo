#include <iostream>
#include <vector>
#include <cmath>
#include <iomanip>
#include <chrono>

using namespace std;

// Точное аналитическое решение задачи y'' + y' = x, y(0) = 0, y'(1) = 1
double exact_solution(double x) {
    return exp(1.0) * (1.0 - exp(-x)) + 0.5 * x * x - x;
}

// Решение краевой задачи методом конечных разностей + метод прогонки (алгоритм Томаса)
vector<double> solve_bvp(int N) {
    double h = 1.0 / N;

    // Коэффициенты трёхдиагональной СЛАУ: a[i]*y[i-1] + b[i]*y[i] + c[i]*y[i+1] = d[i]
    vector<double> a(N + 1, 0.0);
    vector<double> b(N + 1, 0.0);
    vector<double> c(N + 1, 0.0);
    vector<double> d(N + 1, 0.0);

    // Левое граничное условие: y_0 = 0
    b[0] = 1.0;
    c[0] = 0.0;
    d[0] = 0.0;

    // Внутренние узлы сетки: i = 1 ... N - 1
    // Уравнение: (1/h^2 - 1/(2h))*y_{i-1} - (2/h^2)*y_i + (1/h^2 + 1/(2h))*y_{i+1} = x_i
    double inv_h2 = 1.0 / (h * h);
    double inv_2h = 1.0 / (2.0 * h);

    for (int i = 1; i < N; ++i) {
        double x_i = i * h;
        a[i] = inv_h2 - inv_2h;
        b[i] = -2.0 * inv_h2;
        c[i] = inv_h2 + inv_2h;
        d[i] = x_i;
    }

    // Правое граничное условие: (y_N - y_{N-1}) / h = 1  =>  -y_{N-1} + y_N = h
    a[N] = -1.0;
    b[N] = 1.0;
    d[N] = h;

    // 1. Прямой ход прогонки (вычисление прогоночных коэффициентов alpha и beta)
    vector<double> alpha(N + 1, 0.0);
    vector<double> beta(N + 1, 0.0);

    alpha[0] = -c[0] / b[0];
    beta[0] = d[0] / b[0];

    for (int i = 1; i <= N; ++i) {
        double denom = b[i] + a[i] * alpha[i - 1];
        if (i < N) {
            alpha[i] = -c[i] / denom;
        }
        beta[i] = (d[i] - a[i] * beta[i - 1]) / denom;
    }

    // 2. Обратный ход прогонки (восстановление вектора y)
    vector<double> y(N + 1, 0.0);
    y[N] = beta[N];
    for (int i = N - 1; i >= 0; --i) {
        y[i] = alpha[i] * y[i + 1] + beta[i];
    }

    return y;
}

// Вычисление максимальной абсолютной погрешности (равномерная норма)
double compute_max_error(const vector<double>& y, int N) {
    double h = 1.0 / N;
    double max_err = 0.0;
    for (int i = 0; i <= N; ++i) {
        double err = abs(y[i] - exact_solution(i * h));
        if (err > max_err) {
            max_err = err;
        }
    }
    return max_err;
}

int main() {
    // 1. Демонстрация решения на базовой сетке N = 10 (h = 0.1)
    int N = 10;
    double h = 1.0 / N;
    vector<double> y = solve_bvp(N);

    cout << "=== РЕШЕНИЕ КРАЕВОЙ ЗАДАЧИ (N = " << N << ", h = " << h << ") ===\n";
    cout << setw(4) << "i"
         << setw(8) << "x_i"
         << setw(16) << "y_числ"
         << setw(16) << "y_точн"
         << setw(16) << "|Погрешность|" << "\n";
    cout << string(60, '-') << "\n";

    for (int i = 0; i <= N; ++i) {
        double x_i = i * h;
        double y_ex = exact_solution(x_i);
        double err = abs(y[i] - y_ex);

        cout << setw(4) << i
             << fixed << setprecision(1) << setw(8) << x_i
             << fixed << setprecision(6) << setw(16) << y[i]
             << fixed << setprecision(6) << setw(16) << y_ex
             << scientific << setprecision(4) << setw(16) << err << "\n";
    }
    cout << "\nМаксимальная погрешность при h = 0.1: "
         << scientific << setprecision(4) << compute_max_error(y, N) << "\n\n";

    // 2. Экспериментальная оценка времени работы O(N) и сходимости O(h)
    cout << "ОЦЕНКА ВРЕМЕНИ РАБОТЫ И СХОДИМОСТИ ПРИ ИЗМЕЛЬЧЕНИИ СЕТКИ\n";
    cout << setw(10) << "N"
         << setw(14) << "Шаг h"
         << setw(18) << "Max погрешность"
         << setw(18) << "Время (мс)" << "\n";
    cout << string(60, '-') << "\n";

    vector<int> grids = {10, 100, 1000, 10000, 100000};
    for (int n_grid : grids) {
        auto start = chrono::high_resolution_clock::now();
        vector<double> res = solve_bvp(n_grid);
        auto end = chrono::high_resolution_clock::now();

        chrono::duration<double, milli> elapsed = end - start;
        double max_err = compute_max_error(res, n_grid);

        cout << setw(10) << n_grid
             << scientific << setprecision(2) << setw(14) << (1.0 / n_grid)
             << scientific << setprecision(4) << setw(18) << max_err
             << fixed << setprecision(4) << setw(18) << elapsed.count() << "\n";
    }

    return 0;
}
