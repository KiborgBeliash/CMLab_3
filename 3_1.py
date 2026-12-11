import math

def f_exact(x):
    """Точная функция y = e^x + x"""
    return math.exp(x) + x

x_star = -0.5

# Часть а) Равномерные узлы: -2, -1, 0, 1
xa = [-2.0, -1.0, 0.0, 1.0]
ya = [f_exact(x) for x in xa]

# Часть б) Неравномерные узлы: -2, -1, 0.2, 1
xb = [-2.0, -1.0, 0.2, 1.0]
yb = [f_exact(x) for x in xb]

# --- Многочлен Лагранжа ---
def lagrange(x, x_vals, y_vals):
    n = len(x_vals)
    result = 0.0
    for i in range(n):
        term = y_vals[i]
        for j in range(n):
            if i != j:
                # Базисный многочлен li(x)
                term *= (x - x_vals[j]) / (x_vals[i] - x_vals[j])
        result += term
    return result

# --- Многочлен Ньютона (разделенные разности) ---
def get_newton_coeffs(x_vals, y_vals):
    n = len(x_vals)
    coeffs = list(y_vals) # Копия значений y (разн. разности 0-го порядка)
    
    # Заполняем таблицу разделенных разностей "на месте"
    for j in range(1, n):
        for i in range(n - 1, j - 1, -1):
            # f[xi...xi-j] = (f[xi...xi-j+1] - f[xi-1...xi-j]) / (xi - xi-j)
            coeffs[i] = (coeffs[i] - coeffs[i-1]) / (x_vals[i] - x_vals[i-j])
    return coeffs

def eval_newton(x, x_vals, coeffs):
    n = len(coeffs)
    # Схема Горнера для устойчивого счета
    result = coeffs[n-1]
    for i in range(n-2, -1, -1):
        result = result * (x - x_vals[i]) + coeffs[i]
    return result

# --- Решение для части а) ---
print("=== ЧАСТЬ А) Xi = -2, -1, 0, 1 ===")
val_lag_a = lagrange(x_star, xa, ya)
coeffs_a = get_newton_coeffs(xa, ya)
val_newt_a = eval_newton(x_star, xa, coeffs_a)
exact_val = f_exact(x_star)

print(f"Точное значение f({x_star}): {exact_val:.6f}")
print(f"Лагранж: {val_lag_a:.6f} | Погрешность: {abs(exact_val - val_lag_a):.6e}")
print(f"Ньютон:  {val_newt_a:.6f} | Погрешность: {abs(exact_val - val_newt_a):.6e}")

# --- Решение для части б) ---
print("\n=== ЧАСТЬ Б) Xi = -2, -1, 0.2, 1 ===")
val_lag_b = lagrange(x_star, xb, yb)
coeffs_b = get_newton_coeffs(xb, yb)
val_newt_b = eval_newton(x_star, xb, coeffs_b)

print(f"Точное значение f({x_star}): {exact_val:.6f}")
print(f"Лагранж: {val_lag_b:.6f} | Погрешность: {abs(exact_val - val_lag_b):.6e}")
print(f"Ньютон:  {val_newt_b:.6f} | Погрешность: {abs(exact_val - val_newt_b):.6e}")