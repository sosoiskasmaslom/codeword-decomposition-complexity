
from itertools import combinations
from random import sample
from time import time

def main():
    r, n, t = 30, 90, 9
    e = vector(GF(2), n, {
        i: 1 for i in sample(range(n), t)
    })

    H = random_matrix(GF(2), r, n)
    S = e * H.transpose()
    for i in range(r):
        if S[i] == 1:
            S[i] = 0
            break
    #S = random_vector(GF(2), r)

    iter = 0
    e = zero_vector(GF(2), n)
    for cols in combinations(H.columns(),r=int(r)):
        iter += 1
        print(f"\riter {iter}", end='', flush=True)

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
            for i in synd.support():
                e[hist[i]] = 1
                synd[i] += 1
            print(e)

            for umn in combinations(H.delete_columns(hist).columns(),r=int(synd.hamming_weight())):
                if (sum(Matrix(GF(2), umn).transpose().columns()) != vector(GF(2), synd.hamming_weight())):
                    print("YES")


            break

    #print(f'\n{e}')
    print(f'\n{e * H.transpose() == S}')

main()
