def needleman_wunsch(x, y, match=1, mismatch = -1, gap=-1):
    n,m = len(x), len(y)
    F =[[0]*(m+1) for _ in range(n+1)]
    for i in range (1, n+1): F[i][0] = -i*gap # frontera
    for j in range (1, m+1): F[0][j] = -j*gap # Solo huecos
    for i in range (1, m+1):
        s = match if x[i-1] == y[j-1] else mismatch
        F[i][j] = max(F[i-1][j-1] + s, F[i-1][j] - gap, F[i][j-1] - gap)
        return F[n][m],F
                      