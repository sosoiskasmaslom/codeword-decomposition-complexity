
from itertools import combinations
from time import time

def main():
    r, n, t = 25, 50, 9

    H = random_matrix(GF(2), r, n)
    S = random_vector(GF(2), r)

    iter, corr = 1, 0
    tm = time()
    for cols in combinations(H.columns(),r=int(r)):
        M = Matrix(GF(2), cols).transpose()
        if M.rank() != r:
            continue

        hist = [
            H.columns().index(M.column(i))
            for i in range(r)
        ]

        synd = (M.inverse() * S)
        if synd.hamming_weight() == t:
            corr += 1
            e = vector(GF(2), n)
            for i in synd.support():
                e[hist[i]] = 1

        print(
            f"\riteration {iter}",
            f"-- correct {corr}",
            f"-- speed {round(iter/(time()-tm), 3)} iter/s",
            end='',
            flush=True)
        iter += 1

main()
