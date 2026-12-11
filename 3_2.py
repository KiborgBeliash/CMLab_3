x = [-2.0, -1.0, 0.0, 1.0, 2.0]
y = [-1.8647, -0.63212, 1.0, 3.7183, 9.3891]
x_star = -0.5
n = len(x) - 1 # количество интервалов (4)

# Шаг h (равномерная сетка)
h = x[1] - x[0]

# Система уравнений для c_i (метод прогонки)
# Уравнение: c_{i-1} + 4c_i + c_{i+1} = 6/h^2 * (y_{i-1} - 2y_i + y_{i+1})
# Граничные условия: c_0 = 0, c_n = 0

rhs = [0.0] * (n + 1) # Правая часть системы
for i in range(1, n):
    rhs[i] = 6.0 / (h * h) * (y[i-1] - 2*y[i] + y[i+1])

# Метод прогонки (Thomas algorithm)
alpha = [0.0] * (n + 1)
beta = [0.0] * (n + 1)
c_coeff = [0.0] * (n + 1)

# Прямой ход
alpha[1] = -1.0 / 4.0
beta[1] = rhs[1] / 4.0

for i in range(2, n):
    denom = 4.0 + alpha[i-1]
    alpha[i] = -1.0 / denom
    beta[i] = (rhs[i] - beta[i-1]) / denom

# Обратный ход
c_coeff[n] = 0.0 # Граничное условие
for i in range(n-1, 0, -1):
    c_coeff[i] = alpha[i] * c_coeff[i+1] + beta[i]
c_coeff[0] = 0.0 # Граничное условие

spline_A = [0.0] * (n + 1)
spline_B = [0.0] * (n + 1)
spline_C = [0.0] * (n + 1)
spline_D = [0.0] * (n + 1)

for i in range(1, n + 1):
    spline_A[i] = y[i-1]
    spline_C[i] = c_coeff[i-1] / 2.0
    spline_D[i] = (c_coeff[i] - c_coeff[i-1]) / (6.0 * h)
    spline_B[i] = (y[i] - y[i-1])/h - h*(2*c_coeff[i-1] + c_coeff[i])/6.0

# Поиск интервала
idx = 0
for i in range(1, n + 1):
    if x[i-1] <= x_star <= x[i]:
        idx = i
        break

dx = x_star - x[idx-1]
val = spline_A[idx] + spline_B[idx]*dx + spline_C[idx]*dx**2 + spline_D[idx]*dx**3

print(f"Значение кубического сплайна в x={x_star}: {val:.5f}")