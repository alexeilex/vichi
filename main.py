import numpy as np
import matplotlib.pyplot as plt

def plot_heat_equation_solution():
    try:
        data = np.loadtxt('results.csv', delimiter=',', skiprows=1)
    except FileNotFoundError:
        print("Ошибка: файл 'results.csv' не найден!")
        return
    
    x = data[:, 0]  # первая колонка - x
    t = data[:, 1]  # вторая колонка - t
    u_numeric = data[:, 2]  # третья колонка - численное решение
    u_exact = data[:, 3]  # четвертая колонка - точное решение

    # Преобразуем в сеточные координаты
    x_unique = np.unique(x)
    t_unique = np.unique(t)
    X, T = np.meshgrid(x_unique, t_unique)

    #2D массивы
    U_numeric = u_numeric.reshape(len(t_unique), len(x_unique))
    U_exact = u_exact.reshape(len(t_unique), len(x_unique))

    # фигура с четырьмя графиками
    fig = plt.figure(figsize=(20, 5))

    # График 1: Численное решение
    ax1 = fig.add_subplot(141, projection='3d')
    surf1 = ax1.plot_surface(X, T, U_numeric, cmap='plasma', alpha=0.8)
    ax1.set_xlabel('Пространство (x)')
    ax1.set_ylabel('Время (t)')
    ax1.set_zlabel('Температура u(x,t)')
    ax1.set_title('Численное решение')
    fig.colorbar(surf1, ax=ax1, shrink=0.5)

    # График 2: Точное решение
    ax2 = fig.add_subplot(142, projection='3d')
    surf2 = ax2.plot_surface(X, T, U_exact, cmap='viridis', alpha=0.8)
    ax2.set_xlabel('Пространство (x)')
    ax2.set_ylabel('Время (t)')
    ax2.set_zlabel('Температура u(x,t)')
    ax2.set_title('Точное решение')
    fig.colorbar(surf2, ax=ax2, shrink=0.5)

    # График 3: Оба решения вместе
    ax3 = fig.add_subplot(143, projection='3d')
    surf3_1 = ax3.plot_surface(X, T, U_exact, cmap='viridis', alpha=0.6, label='Точное')
    surf3_2 = ax3.plot_surface(X, T, U_numeric, cmap='plasma', alpha=0.6, label='Численное')
    
    ax3.set_xlabel('Пространство (x)')
    ax3.set_ylabel('Время (t)')
    ax3.set_zlabel('Температура u(x,t)')
    ax3.set_title('Сравнение решений')
    
    #я легенда
    from matplotlib.patches import Patch
    legend_elements = [
        Patch(facecolor='green', alpha=0.6, label='Точное решение'),
        Patch(facecolor='purple', alpha=0.6, label='Численное решение')
    ]
    ax3.legend(handles=legend_elements, loc='upper left')

    # График 4: Ошибка
    error = np.abs(U_exact - U_numeric)
    ax4 = fig.add_subplot(144, projection='3d')
    surf4 = ax4.plot_surface(X, T, error, cmap='hot', alpha=0.8)
    ax4.set_xlabel('Пространство (x)')
    ax4.set_ylabel('Время (t)')
    ax4.set_zlabel('Абсолютная ошибка')
    ax4.set_title(f'Ошибка\nМакс: {error.max():.2e}')
    fig.colorbar(surf4, ax=ax4, shrink=0.5)

    plt.tight_layout()
    
    plt.savefig('heat_equation_solution.png', dpi=300, bbox_inches='tight')
    
    print("График сохранен как 'heat_equation_solution.png'")
    

# Вызываем функцию
if __name__ == "__main__":
    plot_heat_equation_solution()