#include <vector>
#include <iostream>
#include <cmath>
#include <fstream>
#include <iomanip>
using namespace std;

// Константы и функции
const double a = 0.027;
const double X_MIN = 0.0;
const double X_MAX = 1.0;
const double T_MIN = 0.0;
const double T_MAX = 1.0;

// Точное решение и функции для граничных условий
double exact_solution(double x, double t) {
    return -pow(x, 4) + x + t * x + pow(t, 2) - t * exp(x);
}

double f(double x, double t) {
    return (x + 2 * t - exp(x)) - a * (-12 * pow(x, 2) - t * exp(x));
}

double mu(double x) {
    return exact_solution(x, 0);  // Начальное условие при t=0
}

double mu1(double t) {
    return exact_solution(0, t);  // Граничное условие при x=0
}

double mu2(double t) {
    return exact_solution(1, t);  // Граничное условие при x=1
}

// Алгоритм Томаса (прогонки)
void thomasAlgorithm(int n, const vector<double>& a_coeff,
                    const vector<double>& b_coeff,
                    const vector<double>& c_coeff,
                    const vector<double>& d_coeff,
                    vector<double>& x) {
    vector<double> alpha(n);
    vector<double> beta(n);
    
    // Прямой ход
    alpha[0] = -c_coeff[0] / b_coeff[0];
    beta[0] = d_coeff[0] / b_coeff[0];
    
    for (int i = 1; i < n; ++i) {
        double denominator = b_coeff[i] + a_coeff[i] * alpha[i-1];
        alpha[i] = -c_coeff[i] / denominator;
        beta[i] = (d_coeff[i] - a_coeff[i] * beta[i-1]) / denominator;
    }
    
    // Обратный ход
    x[n-1] = beta[n-1];
    for (int i = n-2; i >= 0; --i) {
        x[i] = alpha[i] * x[i+1] + beta[i];
    }
}

// Решение уравнения теплопроводности
vector<vector<double>> solve_heat_equation(int Nx, int Nt) {
    double h = (X_MAX - X_MIN) / Nx;
    double tau = (T_MAX - T_MIN) / Nt;
    double sigma = a * tau / (h * h);
    
    // Создание сетки решения
    vector<vector<double>> u(Nt+1, vector<double>(Nx+1, 0.0));
    
    // Начальное условие
    for (int j = 0; j <= Nx; ++j) {
        double x = X_MIN + j * h;
        u[0][j] = mu(x);
    }
    
    // Временные слои
    for (int n = 0; n < Nt; ++n) {
        double t = T_MIN + (n+1) * tau;
        
        // Установка граничных условий
        u[n+1][0] = mu1(t);
        u[n+1][Nx] = mu2(t);
        
        // Создание системы уравнений для внутренних точек
        int system_size = Nx - 1;
        vector<double> a_coeff(system_size);
        vector<double> b_coeff(system_size);
        vector<double> c_coeff(system_size);
        vector<double> d_coeff(system_size);
        
        // Заполнение матрицы системы
        for (int j = 1; j < Nx; ++j) {
            int idx = j - 1;  // Индекс в системных массивах
            double x_val = X_MIN + j * h;
            
            a_coeff[idx] = -sigma;
            b_coeff[idx] = 1.0 + 2.0 * sigma;
            c_coeff[idx] = -sigma;
            d_coeff[idx] = u[n][j] + tau * f(x_val, t);
            
            // Учет граничных условий в правой части
            if (j == 1) {
                d_coeff[idx] += sigma * u[n+1][0];
            }
            if (j == Nx-1) {
                d_coeff[idx] += sigma * u[n+1][Nx];
            }
        }
        
        // Решение системы методом прогонки
        vector<double> solution(system_size);
        thomasAlgorithm(system_size, a_coeff, b_coeff, c_coeff, d_coeff, solution);
        
        // Заполнение решения для внутренних точек
        for (int j = 1; j < Nx; ++j) {
            u[n+1][j] = solution[j-1];
        }
    }
    
    return u;
}


void write_results_to_csv(const vector<vector<double>>& u, 
                         int Nx, int Nt, 
                         const string& filename = "results.csv") {
    double h = (X_MAX - X_MIN) / Nx;
    double tau = (T_MAX - T_MIN) / Nt;
    
    ofstream file(filename);
    
    // Записываем заголовок
    file << "x,t,u_numeric,u_exact\n";
    
    // Устанавливаем высокую точность для чисел
    file << fixed << setprecision(10);
    
    // Записываем данные
    for (int n = 0; n <= Nt; ++n) {
        double t = T_MIN + n * tau;
        for (int j = 0; j <= Nx; ++j) {
            double x = X_MIN + j * h;
            file << x << "," << t << "," << u[n][j] << "," << exact_solution(x, t) << "\n";
        }
    }
    
    file.close();
    cout << "Результаты записаны в файл: " << filename << std::endl;
}


int main() {
    double h=0.1;
    double tau=0.1;
    int Nx=1/h;
    cout << "NX - " << Nx << endl;
    int Nt=1/tau;
    cout << "NT - " << Nt << endl;
    //int Nx = 100;  // Количество шагов по пространству
    //int Nt = 100; // Количество шагов по времени
    
    vector<vector<double>> u = solve_heat_equation(Nx, Nt);
    
    // Вывод результатов для последнего временного слоя
    cout << "Решение уравнения теплопроводности:" << endl;
    for (int j = 0; j <= Nx; ++j) {
        double x = X_MIN + j * (X_MAX - X_MIN) / Nx;
        double t = T_MAX;
        double exact = exact_solution(x, t);
        cout << "x = " << x << ", численное = " << u[Nt][j] 
             << ", точное = " << exact 
             << ", погрешность = " << abs(u[Nt][j] - exact) << endl;
    }
    write_results_to_csv(u, Nx, Nt);
    return 0;
}