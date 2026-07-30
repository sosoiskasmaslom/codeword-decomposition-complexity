
from itertools import combinations
from random import sample


def lee_brickell(Ht, S, t, p):
    n, r = Ht.nrows(), Ht.ncols()
    k = n - r

    for index in combinations(range(n), r):
        M = Matrix(GF(2), [Ht.row(i) for i in index])
        if M.rank() != M.nrows():
            continue

        Minv = M.inverse()
        synd = S * Minv
        A_full = Ht * Minv
        free_positions = [i for i in range(n) if i not in index]
        A = A_full.delete_rows(index)

        for positions in combinations(range(k), p):
            e_free = zero_vector(GF(2), k)
            for i in positions:
                e_free[i] = 1

            e_pivot = synd + e_free * A
            if e_pivot.hamming_weight() <= t - p:
                e_result = zero_vector(GF(2), n)
                for j, pos in enumerate(index):
                    e_result[pos] = e_pivot[j]
                for j, pos in enumerate(free_positions):
                    e_result[pos] = e_free[j]
                return e_result

    return None


def main():
    r, n, t, p = 30, 45, 11, 4
    H = random_matrix(GF(2), r, n)
    Ht = H.transpose()
    e = vector(GF(2), n, {
        i: 1 for i in sample(range(n), t)
    })
    S = e * Ht

    result = lee_brickell(Ht, S, t, p)
    if result is None:
        print("Решение не найдено")
        return

    print(result * Ht == S)
    print(result)


main()
