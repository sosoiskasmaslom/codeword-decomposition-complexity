from itertools import combinations
from random import sample


def prange(Ht, S, t):
    n, r = Ht.nrows(), Ht.ncols()

    for index in combinations(range(n), r):
        M = Matrix(GF(2), [Ht.row(i) for i in index])
        if M.rank() != M.nrows():
            continue

        Minv = M.inverse()
        synd = S * Minv

        if synd.hamming_weight() <= t:
            free_positions = [i for i in range(n) if i not in index]

            e_result = zero_vector(GF(2), n)
            for j, pos in enumerate(index):
                e_result[pos] = synd[j]
            for pos in free_positions:
                e_result[pos] = 0

            return e_result

    return None


def main():
    r, n, t = 30, 45, 11
    H = random_matrix(GF(2), r, n)
    Ht = H.transpose()
    e = vector(GF(2), n, {
        i: 1 for i in sample(range(n), t)
    })
    S = e * Ht

    result = prange(Ht, S, t)
    if result is None:
        print("Решение не найдено")
        return

    print(result * Ht == S)
    print(result)


main()
