
import random

# ============================================================
# НАСТРОЙКА ПАРАМЕТРОВ (Строго по твоим данным)
# ============================================================
F = GF(2)
n = 30   # Общая длина кода
r = 9    # Число проверочных символов (строк матрицы)
t = 3    # Общий вес ошибки
p = 1    # Сколько ошибок ищем в правом блоке I (размера r)

# Теоретическое количество итераций по твоей формуле со схемы
N_iter_theoretical = binomial(n, t) / (binomial(n - r, t - p) * binomial(r, p))

# ============================================================
# ГЕНЕРАЦИЯ ДАННЫХ ДЛЯ ТЕСТА
# ============================================================
while True:
    H_init = random_matrix(F, r, n)
    if H_init.rank() == r:
        break

# Создаем случайную секретную ошибку e_true
indices = random.sample(range(n), t)
e_true = zero_vector(F, n)
for idx in indices:
    e_true[idx] = 1
s = (H_init * e_true.column()).column(0)

# ============================================================
# ВИЗУАЛИЗАЦИЯ ИСХОДНЫХ ДАННЫХ
# ============================================================
print("=" * 70)
print(f"  КОНФИГУРАЦИЯ СИСТЕМЫ: n = {n}, r = {r}, t = {t}, p = {p}")
print("=" * 70)
print(f"Сгенерированная проверочная матрица H_init ({r} x {n}):")
print(H_init)
print(f"\nФактический ранг H: {H_init.rank()} (Полный ранг: {H_init.rank() == r})")
print(f"Сгенерированный синдром s: {s}")
print(f"Истинный искомый вектор ошибки e_true: {e_true}")
print(f"Теоретическое число итераций для успеха: ~{float(N_iter_theoretical):.2f}")
print("=" * 70)
print("Запуск цикла случайного поиска по твоей схеме...")

# ============================================================
# ОСНОВНОЙ ЦИКЛ АЛГОРИТМА (СХЕМА LEE-BRICKELL)
# ============================================================
all_columns = list(range(n))

# Новые счетчики для твоей статистики
outer_iterations = 0      # Сколько раз сменили базис (внешний цикл)
total_subsets_checked = 0 # Сколько всего комбинаций перебрал Subsets (внутренний цикл)
solutions_found = 0       # Сколько всего математических решений нашли

while True:
    outer_iterations += 1

    # 1. Выбираем r случайных столбцов для правого блока I
    pivots = sorted(random.sample(all_columns, r))
    non_pivots = [i for i in range(n) if i not in pivots]

    # Строим полную перестановку: сначала свободные (n-r), потом опорные (r) (I СПРАВА)
    perm = non_pivots + pivots
    H_perm = H_init.matrix_from_columns(perm)

    # Вырезаем правый блок для проверки обратимости (последние r столбцов)
    A = H_perm.matrix_from_columns(range(n - r, n))
    if not A.is_invertible():
        continue

    U = A.inverse()

    # Приводим к каноническому виду [ H_tilde | I ] как на рисунке
    H_sys = U * H_perm
    s_tilde = (U * s.column()).column(0)

    # Вырезаем блок H_tilde (первые n-r столбцов)
    H_tilde = H_sys.matrix_from_columns(range(0, n - r))

    # 2. ПЕРЕБОР ПОДМНОЖЕСТВ (Твой Subsets)
    found = False
    for e_p_indices in Subsets(range(r), p):
        total_subsets_checked += 1 # Считаем каждую микро-итерацию перебора

        # Строим правый вектор ошибки веса p (длина r)
        e_p = zero_vector(F, r)
        for idx in e_p_indices:
            e_p[idx] = 1

        # Вычисляем модифицированный синдром
        syndrome_mod = s_tilde + e_p

        # Решаем линейную систему уравнений H_tilde * e_left = syndrome_mod
        try:
            e_left = H_tilde.solve_right(syndrome_mod)
        except ValueError:
            continue

        # Проверяем строгое условие весов по твоей схеме (левая часть должна быть t - p)
        if e_left.hamming_weight() == (t - p):

            # Собираем полный вектор ошибки длины n в переставленных координатах
            e_permuted = vector(F, list(e_left) + list(e_p))

            # Возвращаем координаты в исходный порядок (длина n)
            e_final = zero_vector(F, n)
            for i, orig_col in enumerate(perm):
                e_final[orig_col] = e_permuted[i]

            # Финальная жесткая проверка синдрома и веса
            if (H_init * e_final.column()).column(0) == s and e_final.hamming_weight() == t:
                solutions_found += 1 # Нашли математически верное решение веса t

                # Если нашли именно e_true, завершаем алгоритм
                if e_final == e_true:
                    print(f"\n[УСПЕХ] Истинное решение e_true успешно найдено!")
                    print(f"Систематическая матрица H_sys [ H_tilde | I ] (блок I стоит справа):\n")
                    print(H_sys)
                    print("-" * 70)
                    print(f"Найденный вектор ошибки e: {e_final}")
                    print(f"Вес найденной ошибки: {e_final.hamming_weight()}")
                    print("-" * 70)

                    # БЛОК СТАТИСТИКИ С ТВОЕЙ СХЕМЫ
                    print(" СТАТИСТИКА ВЫЧИСЛИТЕЛЬНОЙ СЛОЖНОСТИ С ТВОЕЙ СХЕМЫ:")
                    print(f" * КОЛ-ВО ИТЕРАЦИЙ (смена базиса / внешний цикл):     {outer_iterations}")
                    print(f" * СЛОЖНОСТЬ ИТЕРАЦИЙ (всего перебрано Subsets):      {total_subsets_checked}")
                    print(f" * СКОЛЬКО НАШЁЛ РЕШЕНИЙ (подходящих векторов веса t): {solutions_found}")
                    print(f" * Среднее число Subsets на одну итерацию базиса:    {binomial(r, p)}")
                    print("=" * 70)

                    found = True
                    break

    if found:
        break
