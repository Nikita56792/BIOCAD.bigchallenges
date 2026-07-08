import heapq

def prim_algorithm(graph, start_city):

    mst = []

    visited = set([start_city])

    avaiable_edges = [
        (cost, start_city, neighbor)
        for neighbor, cost in graph[start_city].items()
    ]

    heapq.heapify(avaiable_edges)

    while avaiable_edges and len(visited) < len(graph):

        cost, city_from, city_to = heapq.heappop(avaiable_edges)

        if city_to not in visited:

            visited.add(city_to)

            mst.append((city_from, city_to, cost))

            for next_neighbor, next_cost in graph[city_to].items():
                if next_neighbor not in visited:
                    heapq.heappush(avaiable_edges, (next_cost, city_to, next_neighbor))
    return mst

my_graph = {
    'A': {'B': 2, 'C': 3},
    'B': {'A':2, 'C':1, 'D': 1},
    'C': {'A': 3, 'B': 1, 'D': 4},
    'D': {'A':1, 'C':1}
}

result = prim_algorithm(my_graph, 'A')

print("result:")

for frm, to, cost in result:
    print(f"Из {frm} в {to} (цена: {cost})")