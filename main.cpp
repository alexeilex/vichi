#include <vector>
#include <iostream>
#include <cmath>
#include <fstream>
#include <iomanip>
//g++ main.cpp -o prog -no-M_PIe
using namespace std;

// Параметры задачи
const double a = 0.33;          // скорость переноса
const double X_MIN = 0.0;
const double X_MAX = 1.0;
const double T_MIN = 0.0;
const double T_MAX = 1.0;

// Точное решение
double exact_solution(double x, double t) {
    return x*x*x - 0.5 * sin(2.0 * M_PI * t) + x - 3.5 * t;
}





// Начальное условие phi(x) = u(x,0)
double phi(double x) {
    return exact_solution(x, 0.0); // x^3 + x
}




// Граничное условие слева (x=0), т.к. a>0
double g1(double t) {
    return exact_solution(0.0, t); // -0.5*sin(2 pi t) - 3.5 t
}




// Набор правой части f(x,t) = u_t + a u_x
double f_rhs(double x, double t) {
    // u_t = -pi cos(2pi t) - 3.5
    double u_t = -M_PI * cos(2.0 * M_PI * t) - 3.5;
    // u_x = 3 x^2 + 1
    double u_x = 3.0 * x * x + 1.0;
    return u_t + a * u_x;
}





// Решение уравнения переноса разностью вперед
vector<vector<double>> solve_transport(int Nx, int Nt, double h, double tau) {
    // Nx: число отрезков по x (число узлов = Nx+1)
    // Nt: число отрезков по t (число временных слоёв = Nt+1)
    double lambda = a * tau / h; // -коэффициент

    if (lambda > 1.0) {
        cerr << "Warning: condition violated: a * tau / h = " << lambda
             << " > 1.0. Схема может быть неустойчивой.\n";
    }

    vector<vector<double>> u(Nt+1, vector<double>(Nx+1, 0.0));

    // начальное условие
    for (int j = 0; j <= Nx; ++j) {
        double x = X_MIN + j * h;
        u[0][j] = phi(x);
    }

    // временной шаг
    for (int n = 0; n < Nt; ++n) {
        double t_n = T_MIN + n * tau;
        double t_np1 = T_MIN + (n+1) * tau;

        // граничное условие слева (задано)
        //u[n][0] = g1(t_n);        
        u[n+1][0] = g1(t_np1);    

        // шаг апвинд (a > 0)
        for (int j = 1; j <= Nx; ++j) {
            double x_j = X_MIN + j * h;
            double convective = - lambda * (u[n][j] - u[n][j-1]); // -a*tau/h*(u_j - u_{j-1})
            double source = tau * f_rhs(x_j, t_n); // правая часть берём в момент t_n
            u[n+1][j] = u[n][j] + convective + source;
        }
    }

    return u;
}





void write_results_to_csv(const vector<vector<double>>& u,
                          int Nx, int Nt, double h, double tau,
                          const string& filename = "results.csv") {
                            string full_path = "H:/vichi/" + filename;
    ofstream file(full_path);
    
    if (!file.is_open()) {
        cerr << "Ошибка: не удалось открыть файл " << full_path << endl;
        return;
    }
    file << "x,t,u_numeric,u_exact,abs_error\n";
    file << fixed << setprecision(10);
    for (int n = 0; n <= Nt; ++n) {
        double t = T_MIN + n * tau;
        for (int j = 0; j <= Nx; ++j) {
            double x = X_MIN + j * h;
            double exact = exact_solution(x, t);
            file << x << "," << t << "," << u[n][j] << "," << exact << "," << fabs(u[n][j] - exact) << "\n";
        }
    }
    file.close();
    cout << "Результаты записаны в файл: " << filename << "\n";
}

void check_convergence_order() {
    vector<double> hs = {0.1, 0.05, 0.025, 0.0125, 0.00625};
    vector<double> errors;
    
    cout << "\nПроверка порядка сходимости O(tau + h):\n";
    cout << "h       tau       lambda        max_error\n";
    cout << fixed << setprecision(6);
    
    for (int i = 0; i < hs.size(); i++) {
        double h = hs[i];
        
        // 1. Сначала определяем целое Nx
        int Nx = static_cast<int>((X_MAX - X_MIN) / h);
        double h_actual = (X_MAX - X_MIN) / Nx;  // фактический шаг
        
        // 2. Выбираем tau так, чтобы lambda = 0.8 точно
        double tau = 0.8 * h_actual / a;
        int Nt = static_cast<int>((T_MAX - T_MIN) / tau);
        double tau_actual = (T_MAX - T_MIN) / Nt;  // фактический шаг по времени
        
        // 3. Пересчитываем фактический lambda
        double lambda_actual = a * tau_actual / h_actual;
        
        auto u = solve_transport(Nx, Nt, h_actual, tau_actual);
        
        // Вычисляем максимальную ошибку
        double max_err = 0.0;
        for (int j = 0; j <= Nx; j++) {
            double x = X_MIN + j * h_actual;
            double err = fabs(u[Nt][j] - exact_solution(x, T_MAX));
            max_err = max(max_err, err);
        }
        
        errors.push_back(max_err);
        
        // Вычисляем порядок сходимости
           
         cout << h_actual << " " << tau_actual << " " << lambda_actual 
                 << " " << max_err << endl;

    }
}



int main() {
    // Параметры сетки (можно менять)
    double h = 0.01;    // шаг по пространству
    double tau = 0.01; // выбираем tau

    int Nx = static_cast<int>(round((X_MAX - X_MIN) / h));
    int Nt = static_cast<int>(round((T_MAX - T_MIN) / tau));
    
    cout << "Параметры сетки: h = " << h << ", tau = " << tau << "\n";
    cout << "Nx = " << Nx << ", Nt = " << Nt << "\n";
    cout << " lambda = " << (a * tau / h) << "\n";
    if(tau*a/h>=1.0) {
        cout << "WARNING: LAMBDA> 1.0\n. Scheme might be incorrect";
    }
    cout << "error approximately const*(tau+h)=O(tau+h), tau+h = " << tau+h <<endl;
    auto u = solve_transport(Nx, Nt, h, tau);


    // вычисление максимальной погрешности
double max_err = 0.0;
double x_max_error = 0.0;
double t_max_error = 0.0;

cout << fixed << setprecision(8);
for (int n = 0; n <= Nt; ++n) {  // время
    double t = T_MIN + n * tau;
    for (int j = 0; j <= Nx; ++j) { //пространство
        double x = X_MIN + j * h;
        double numeric = u[n][j];  
        double exact = exact_solution(x, t);
        double err = fabs(numeric - exact);
        if (err > max_err) {
            max_err = err;
            t_max_error = t;
            x_max_error = x;
        }
    }
}

cout << "Максимальная погрешность: " << max_err 
     << " достигается в точке (x=" << x_max_error 
     << ", t=" << t_max_error << ")" << endl;

    write_results_to_csv(u, Nx, Nt, h, tau);
/*    // Таблица зависимости ошибки от шагов.
    cout << "\nКраткая таблица: изменение max error при уменьшении h и tau (только демонстрация)\n";
    for (double hh = 0.1; hh >= 0.001; hh /= 10.0) {
        
        double tt = 0.8 * hh / a; 
        int Nx2 = static_cast<int>(round((X_MAX - X_MIN) / hh));
        int Nt2 = static_cast<int>(round((T_MAX - T_MIN) / tt));
        auto u2 = solve_transport(Nx2, Nt2, hh, tt);
        double max_err2 = 0.0;
        for (int j = 0; j <= Nx2; ++j) {
            double x = X_MIN + j * hh;
            double err = fabs(u2[Nt2][j] - exact_solution(x, T_MAX));
            if (err > max_err2) max_err2 = err;
        }
        cout << "h=" << hh << " tau=" << tt << "  max_err=" << max_err2 << "\n";
    }
*/

    check_convergence_order();
    return 0;
}