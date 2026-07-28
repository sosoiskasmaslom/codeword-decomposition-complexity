
from itertools import combinations
from math import ceil, floor
from random import sample
from time import time


def shtern(Ht, S, t, p, l):
    for index in combinations(range(Ht.nrows()), r=int(Ht.ncols())):
        e = zero_vector(GF(2), Ht.nrows())
        M = Matrix(GF(2), [
            Ht.row(i) for i in index
        ])

        if M.rank() != M.nrows():
            continue

        synd = S*M.inverse()
        A = (Ht * M.inverse()).delete_rows(index[:l]) # Warning
        k, px, py = A.nrows(), ceil(p/2), floor(p/2)

        X = Matrix(GF(2), Matrix(GF(2), A.columns()[:l]).columns()[:int(k/2)])
        Y = Matrix(GF(2), Matrix(GF(2), A.columns()[:l]).columns()[int(k/2):])
        Sl = vector(GF(2), [
            S[i] for i in range(len(S)) if i < l
        ])

        # 03880197
        L = dict()
        for positions in combinations(range(int(k/2)), int(p/2)):
            v = zero_vector(GF(2), X.nrows())
            for i in positions:
                v[i] = 1
            L[ (v * X).set_immutable() ] = v

        itr = 0
        for positions in combinations(range(int(k/2)), int(p/2)):
            v = zero_vector(GF(2), Y.nrows())
            for i in positions:
                v[i] = 1
            word = (v * Y + Sl).set_immutable()
            if word in L:
                result = vector(GF(2), list(L[word]) + list(positions))
                break

        e = zero_vector(GF(2), A.nrows())
        for r in result:
            e[r] = 1

        if synd + e*A != t-p:
            pass # Нужно учесть единичную матрицу

    return e

def main():
    r, n, t, p, l = 30, 45, 9, 4, 6

    H = random_matrix(GF(2), r, n)
    Ht = H.transpose()

    e = vector(GF(2), n, {
        i: 1 for i in sample(range(n), t)
    })
    S = e * Ht

    #print(shtern(Ht, S, t, p, l) * Ht == S)
    print(shtern(Ht, S, t, p, l))

main()
