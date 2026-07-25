
from itertools import combinations
from random import sample
from time import time

def main():
    r, n, t, l = 15, 45, 9, 10
    e = vector(GF(2), n, {
        i: 1 for i in sample(range(n), t)
    })

    H = random_matrix(GF(2), r, n)
    S = e * H.transpose()
    for i in range(r):
        if S[i] == 0:
            S[i] ^= 1
            break

    e = zero_vector(GF(2), n)
    itr  = 0
    for cols in combinations(H.columns(),r=int(r)):
        #print(f"\riteration {(itr := itr + 1)}", end='', flush=True)
        M = Matrix(GF(2), cols).transpose()
        if M.rank() != r:
            continue

        hist = [
            H.columns().index(M.column(i))
            for i in range(r)
        ]

        synd = (M.inverse() * S)
        if synd.hamming_weight() >= t:
            e = vector(GF(2), n)
            p = synd.hamming_weight() - t
            for i in synd.support():
                e[hist[i]] = 1
                p += 1

            if p > 0:
                Sl, el = S[-l:], hist[-l:]
                M = H.delete_columns(set(hist)-set(el))[-l:]
                L = dict()
                k = int((n-r+l) / 2)

                for hx in combinations(M.columns()[:k], r=int(p/2)):
                    print(f"\riteration {(itr := itr + 1)}", end='', flush=True)
                    L[(sum(hx) + Sl).set_immutable()] = None

                for hy in combinations(M.columns()[k:], r=int(p/2)):
                    if sum(hy).set_immutable() in L:
                        print("\nyes")
                        break

            break

    print(f'\n{e * H.transpose() == S}')


main()
