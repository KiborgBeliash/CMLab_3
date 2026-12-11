import math

def func(x):
    """Функция y = 1 / (256 - x^4)"""
    return 1.0 / (256.0 - x**4)

a = -2.0  # X0
b = 2.0   # Xk
h1 = 1.0
h2 = 0.5

# --- Методы интегрирования ---

def integrate_rectangles(f, a, b, h):
    """Метод прямоугольников (средние точки)"""
    n = int(round((b - a) / h))
    total = 0.0
    for i in range(n):
        mid = a + (i + 0.5) * h
        total += f(mid)
    return total * h

def integrate_trapezoids(f, a, b, h):
    """Метод трапеций"""
    n = int(round((b - a) / h))
    total = 0.5 * (f(a) + f(b))
    for i in range(1, n):
        total += f(a + i * h)
    return total * h

def integrate_simpson(f, a, b, h):
    """Метод Симпсона"""
    n = int(round((b - a) / h))
    if n % 2 != 0: 
        n += 1 # Симпсон требует четного числа интервалов
        h = (b - a) / n # корректируем шаг если нужно
    
    total = f(a) + f(b)
    for i in range(1, n):
        x = a + i * h
        coeff = 4 if i % 2 != 0 else 2
        total += coeff * f(x)
    return total * h / 3

# --- Вычисления ---

# Для h1 = 1.0
I_rect_1 = integrate_rectangles(func, a, b, h1)
I_trap_1 = integrate_trapezoids(func, a, b, h1)
I_simp_1 = integrate_simpson(func, a, b, h1)

# Для h2 = 0.5
I_rect_2 = integrate_rectangles(func, a, b, h2)
I_trap_2 = integrate_trapezoids(func, a, b, h2)
I_simp_2 = integrate_simpson(func, a, b, h2)

# --- Метод Рунге-Ромберга ---
# F уточненное = (k^p * F_h2 - F_h1) / (k^p - 1), где k = h1/h2 = 2
# p=2 для прямоугольников и трапеций, p=4 для Симпсона

def runge_romberg(f_h1, f_h2, p):
    k = h1 / h2 # k = 2.0
    return (k**p * f_h2 - f_h1) / (k**p - 1)

I_rect_refined = runge_romberg(I_rect_1, I_rect_2, 2)
I_trap_refined = runge_romberg(I_trap_1, I_trap_2, 2)
I_simp_refined = runge_romberg(I_simp_1, I_simp_2, 4)

# --- Вывод результатов ---
print(f"Интеграл от {a} до {b} для функции 1/(256-x^4)")
print("-" * 60)
print(f"{'Метод':<15} | {'h1='+str(h1):<12} | {'h2='+str(h2):<12} | {'Уточненное':<12}")
print("-" * 60)
print(f"{'Прямоугольники':<15} | {I_rect_1:<12.6f} | {I_rect_2:<12.6f} | {I_rect_refined:<12.6f}")
print(f"{'Трапеции':<15} | {I_trap_1:<12.6f} | {I_trap_2:<12.6f} | {I_trap_refined:<12.6f}")
print(f"{'Симпсон':<15} | {I_simp_1:<12.6f} | {I_simp_2:<12.6f} | {I_simp_refined:<12.6f}")
print("-" * 60)

# Точное значение для проверки (если известно)
# Интеграл 1/(256-x^4) dx = ... сложная формула, но можно численно проверить с очень мелким шагом
exact_check = integrate_simpson(func, a, b, 0.001)
print(f"Эталонное значение (Симпсон h=0.001): {exact_check:.6f}")