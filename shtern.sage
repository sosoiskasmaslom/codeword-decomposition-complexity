
from itertools import combinations
from math import ceil, floor
from random import sample


def shtern(Ht, S, t, p, l):
    n, r = Ht.nrows(), Ht.ncols()
    k = n - r                      # число "свободных" (не опорных) позиций
    px, py = ceil(p / 2), floor(p / 2)
    k1 = ceil(k / 2)               # размер первой половины свободных позиций
    k2 = k - k1                    # размер второй половины

    Sl_full = None  # для читаемости, ниже переопределяется на каждой итерации

    for index in combinations(range(n), r):
        M = Matrix(GF(2), [Ht.row(i) for i in index])
        if M.rank() != M.nrows():
            continue

        Minv = M.inverse()
        synd = S * Minv                       # синдром в новой системе координат
        A_full = Ht * Minv                     # n x r
        free_positions = [i for i in range(n) if i not in index]
        A = A_full.delete_rows(index)          # k x r, строки соответствуют free_positions

        # l координат синдрома, по которым ищем совпадение (meet-in-the-middle)
        Sl = vector(GF(2), [synd[i] for i in range(l)])

        X = A[:k1, :l]   # k1 x l
        Y = A[k1:, :l]   # k2 x l

        # Таблица L: ключ = v*X (immutable-вектор), значение = список векторов v (позиций)
        L = dict()
        for positions in combinations(range(k1), px):
            v = zero_vector(GF(2), k1)
            for i in positions:
                v[i] = 1
            key = v * X
            key.set_immutable()
            L.setdefault(key, []).append(positions)

        found = False
        e_free = None

        for positions_y in combinations(range(k2), py):
            vy = zero_vector(GF(2), k2)
            for i in positions_y:
                vy[i] = 1

            target = Sl + vy * Y
            target.set_immutable()

            if target not in L:
                continue

            for positions_x in L[target]:
                e_free_candidate = zero_vector(GF(2), k)
                for i in positions_x:
                    e_free_candidate[i] = 1
                for i in positions_y:
                    e_free_candidate[k1 + i] = 1

                e_pivot_candidate = synd + e_free_candidate * A
                if e_pivot_candidate.hamming_weight() <= t - p:
                    e_free = e_free_candidate
                    e_pivot = e_pivot_candidate
                    found = True
                    break

            if found:
                break

        if not found:
            continue

        # Собираем полный вектор ошибки длины n в исходном порядке координат
        e_result = zero_vector(GF(2), n)
        for j, pos in enumerate(index):
            e_result[pos] = e_pivot[j]
        for j, pos in enumerate(free_positions):
            e_result[pos] = e_free[j]

        return e_result

    return None  # не нашли подходящий information set (не должно происходить на разумных параметрах)


def main():
    r, n, t, p, l = 30, 45, 11, 4, 6
    H = random_matrix(GF(2), r, n)
    Ht = H.transpose()
    e = vector(GF(2), n, {
        i: 1 for i in sample(range(n), t)
    })
    S = e * Ht

    result = shtern(Ht, S, t, p, l)
    if result is None:
        print("Решение не найдено")
        return

    print(result * Ht == S)
    print(result)


main()
