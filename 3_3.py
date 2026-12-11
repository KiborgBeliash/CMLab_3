import matplotlib.pyplot as plt

x = [-3.0, -2.0, -1.0, 0.0, 1.0, 2.0]
y = [-2.9502, -1.8647, -0.63212, 1.0, 3.7183, 9.3891]
N = len(x)

# Функция для расчета сумм степеней x
def sum_pow_x(p):
    return sum([xi**p for xi in x])

# Функция для расчета сумм x^p * y
def sum_pow_x_y(p):
    return sum([(xi**p) * yi for xi, yi in zip(x, y)])

# --- Аппроксимация 1-й степени: y = a0 + a1*x ---
S0 = N
S1 = sum_pow_x(1)
S2 = sum_pow_x(2)
Sy = sum_pow_x_y(0)
Sxy = sum_pow_x_y(1)

det = S0 * S2 - S1 * S1
a1_1 = (S0 * Sxy - S1 * Sy) / det
a0_1 = (Sy - S1 * a1_1) / S0

error1 = sum([(yi - (a0_1 + a1_1 * xi))**2 for xi, yi in zip(x, y)])

# --- Аппроксимация 2-й степени: y = a0 + a1*x + a2*x^2 ---
S3 = sum_pow_x(3)
S4 = sum_pow_x(4)
Sx2y = sum_pow_x_y(2)

# Решаем систему 3x3 методом Гаусса
# Матрица:
# [ S0  S1  S2 ]
# [ S1  S2  S3 ]
# [ S2  S3  S4 ]
# Вектор: [ Sy, Sxy, Sx2y ]

# Прямой ход
m10 = S1/S0; m20 = S2/S0
r1_1 = S2 - m10*S1; r1_2 = S3 - m10*S2; rhs1 = Sxy - m10*Sy
r2_1 = S3 - m20*S1; r2_2 = S4 - m20*S2; rhs2 = Sx2y - m20*Sy

m21 = r2_1/r1_1
r2_2_new = r2_2 - m21*r1_2
rhs2_new = rhs2 - m21*rhs1

a2_2 = rhs2_new / r2_2_new
a1_2 = (rhs1 - r1_2*a2_2) / r1_1
a0_2 = (Sy - S1*a1_2 - S2*a2_2) / S0

error2 = sum([(yi - (a0_2 + a1_2*xi + a2_2*xi**2))**2 for xi, yi in zip(x, y)])

print(f"МНК 1-й степени: y = {a0_1:.4f} + {a1_1:.4f}x")
print(f"Сумма квадратов ошибок (1 степ): {error1:.4f}")
print(f"МНК 2-й степени: y = {a0_2:.4f} + {a1_2:.4f}x + {a2_2:.4f}x^2")
print(f"Сумма квадратов ошибок (2 степ): {error2:.4f}")

# Построение графиков
x_plot = [min(x) + i*(max(x)-min(x))/100 for i in range(101)]
y1_plot = [a0_1 + a1_1*xi for xi in x_plot]
y2_plot = [a0_2 + a1_2*xi + a2_2*xi**2 for xi in x_plot]

plt.scatter(x, y, color='red', label='Табличные данные')
plt.plot(x_plot, y1_plot, label='МНК 1-й степени')
plt.plot(x_plot, y2_plot, label='МНК 2-й степени')
plt.legend()
plt.title("Аппроксимация МНК (Вариант 17)")
plt.grid(True)
plt.show()