def read_matrix():
    line = input().strip()
    matrix = [
        [int(x) for x in row.split()]
        for row in line.split(';')
        if row.strip()
    ]
    return matrix


matrix = read_matrix()
# print(matrix)

# print(len([[1, 2], [1,2,3], [4,2 ,3 , 4]]))

'''рабочий вариант'''
ln_mt = len(matrix)
ln_alignment = len(matrix[0])
# sm = float('-inf')
sm = 0
# for i in range(ln_mt):
#     while ln_mt != 0:
#         mn = min(matrix[i])
#         matrix[i + 1] = matrix[i].pop(matrix[i].index(min(matrix[i])))
#         sm += min(matrix[i])
#         ln_mt -= 1

for i in range(ln_mt):
    mn = min(matrix[i])
    # matrix[i + 1] = matrix[i].pop(matrix[i].index(min(matrix[i])))
    sm += mn

print(sm)

# 1 2 3
# 4 5 6
# 7 8 9

# for i in range(len(matrix) - 1):
#     if not matrix[i]:
#         continue
#     min_val = min(matrix[i])
#     idx = matrix[i].index(min_val)
#     removed = matrix[i].pop(idx)
#     matrix[i + 1].append(removed)


# print(matrix)

# def prim(matrix):
#     n = len(matrix)
#     used = [False] * n
#     min_e = [float('inf')] * n
#     min_e[0] = 0
#     total = 0

#     for _ in range(n):
#         u = min((v for v in range(n) if not used[v]), key=lambda v: min_e[v])
#         used[u] = True
#         total += min_e[u]
#         for v in range(n):
#             if matrix[u][v] and not used[v] and matrix[u][v] < min_e[v]:
#                 min_e[v] = matrix[u][v]

#     return total


# matrix = read_matrix()
# print(prim(matrix))