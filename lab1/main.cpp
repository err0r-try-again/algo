#include <iostream>
#include <utility>
#include <chrono>
#include <random>
#include <iomanip>
#include <vector>
#include <queue>
#include <list>

using namespace std;

// Пирамидальная сортировка

void sift(double* A, int i, int m)
{
    int j = i;
    int k = i * 2 + 1;

    while (k <= m) {
        if (k < m && A[k] < A[k+1])
            ++k;

        if (A[j] < A[k]) {
            swap(A[j], A[k]);
            j = k;
            k = k * 2 + 1;
        }

        else
            break;
    }
}

void heap_sort(double *A, int n)
{
    if (n <= 1)
        return;

    for (int i = n / 2; i >= 0; --i)
        sift(A, i, n - 1);

    for (int m = n - 1; m >= 1; --m) {
        swap(A[0], A[m]);
        sift(A, 0, m - 1);
    }
}


// Топологическая сортировка

vector<int> kahn_sort(int V, const vector<list<int>>& adj)
{
    // Вычисляем полустепень захода indegree[v] для каждой вершины
    vector<int> indegree(V, 0);

    for (int v = 0; v < V; ++v) {
        for (int u : adj[v])
            ++indegree[u];
    }

    // Помещаем в очередь все вершиины с indegree[v] == 0
    queue<int> q;
    for (int v = 0; v < V; ++v) {
        if (indegree[v] == 0)
            q.push(v);
    }

    // Создаём пустой список результата
    vector<int> topo_order;
    topo_order.reserve(V);

    // Извлекаем вершину и обновляем соседей, пока не закончится очередь
    while (!q.empty()) {
        int v = q.front();
        q.pop();
        topo_order.push_back(v);

        for (int u : adj[v]) {
            --indegree[u];

            if (indegree[u] == 0)
                q.push(u);
        }
    }

    // Проверка на цикл
    if (static_cast<int>(topo_order.size()) < V)
        return {};

    return topo_order;
}


// Вспомогательные функции
void print_array(const double* A, int n)
{
    for (int i = 0; i < n; ++i)
        cout << A[i] << (i + 1 < n ? " " : "");

    cout << '\n';
}

void benchmark_heapsort(int n)
{
    mt19937 gen(42);
    uniform_real_distribution<double> dist(-1000.0, 1000.0);

    // Лучший случай, когда все элементы одинаковы O(n)
    vector<double> best(n, 7.0);

    // Средний случай, когда набор случайный O(n log n)
    vector<double> avg(n);
    for (int i = 0; i < n; ++i)
        avg[i] = dist(gen);

    // Худший случай, когда массив с максимальным числом обменов при просеивании O(n log n)
    vector<double> worst(n);
    for (int i = 0; i < n; ++i)
        worst[i] = static_cast<double>(i);

    auto measure = [&](vector<double>& data) -> double {
        auto start = chrono::high_resolution_clock::now();
        heap_sort(data.data(), static_cast<int>(data.size()));
        auto end = chrono::high_resolution_clock::now();
        chrono::duration<double, milli> diff = end - start;
        return diff.count();
    };

    cout << "Замеры времени для пирамидальной сортировки (N = " << n << "):\n";
    cout << "Лучший случай (равные элементы): " << fixed << setprecision(4) << measure(best) << " ms\n";
    cout << "Средний случай (случайный массив): " << fixed << setprecision(4) << measure(avg) << " ms\n";
    cout << "Худший случай (возрастающий): " << fixed << setprecision(4) << measure(worst) << " ms\n";
}

void benchmark_kahn(int V)
{
    auto measure = [&](const std::vector<std::list<int>>& adj) -> double {
        auto start = std::chrono::high_resolution_clock::now();
        volatile size_t res_size = kahn_sort(V, adj).size();
        (void)res_size;
        auto end = std::chrono::high_resolution_clock::now();
        std::chrono::duration<double, std::milli> diff = end - start;
        return diff.count();
    };

    // Лучший случай: граф без ребер (|E| = 0), сложность Theta(|V|)
    std::vector<std::list<int>> best_graph(V);

    // Средний случай: разреженный DAG (|E| ~ 3 * |V|), сложность Theta(|V| + |E|)
    std::vector<std::list<int>> avg_graph(V);
    std::mt19937 gen(42);
    for (int u = 0; u < V - 1; ++u) {
        for (int k = 0; k < 3; ++k) {
            std::uniform_int_distribution<int> dist(u + 1, V - 1);
            avg_graph[u].push_back(dist(gen));
        }
    }

    // Худший случай: плотный DAG / цепочка с большим числом ребер, сложность Theta(|V| + |E|)
    std::vector<std::list<int>> worst_graph(V);
    int limit = std::min(V, 2000); // ограничиваем для быстрого построения ребер
    for (int u = 0; u < limit; ++u) {
        for (int v = u + 1; v < limit; ++v) {
            worst_graph[u].push_back(v);
        }
    }

    cout << "Замеры времени для алгоритма Кана (|V| = " << V << "):\n";
    cout << "Лучший случай (|E| = 0): " << fixed << setprecision(4) << measure(best_graph) << " ms\n";
    cout << "Средний случай (|E| ~ 3|V|): " << fixed << setprecision(4) << measure(avg_graph) << " ms\n";
    cout << "Худший случай (плотный DAG): " << fixed << setprecision(4) << measure(worst_graph) << " ms\n";
}




int main()
{
    std::cout << "1. ДЕМОНСТРАЦИЯ ПИРАМИДАЛЬНОЙ СОРТИРОВКИ\n";
    double demo_arr[] = {12.5, 4.0, 19.2, 1.8, 7.3, 15.0, 3.1};
    int demo_n = sizeof(demo_arr) / sizeof(demo_arr[0]);

    std::cout << "Исходный массив:       ";
    print_array(demo_arr, demo_n);

    heap_sort(demo_arr, demo_n);

    std::cout << "Отсортированный массив: ";
    print_array(demo_arr, demo_n);
    std::cout << "\n";

    benchmark_heapsort(50000);

    std::cout << "\n\n2. ДЕМОНСТРАЦИЯ ТОПОЛОГИЧЕСКОЙ СОРТИРОВКИ (АЛГОРИТМ КАНА)\n";
    // Пример 1: ациклический граф (DAG) из 6 вершин
    int V1 = 6;
    std::vector<std::list<int>> dag(V1);
    dag[5].push_back(2);
    dag[5].push_back(0);
    dag[4].push_back(0);
    dag[4].push_back(1);
    dag[2].push_back(3);
    dag[3].push_back(1);

    std::vector<int> order = kahn_sort(V1, dag);
    if (order.empty()) {
        std::cout << "Граф 1 содержит цикл! Топологическая сортировка невозможна.\n";
    } else {
        std::cout << "Топологический порядок для графа 1 (DAG): ";
        for (size_t i = 0; i < order.size(); ++i) {
            std::cout << order[i] << (i + 1 < order.size() ? " -> " : "\n");
        }
    }

    // Пример 2: граф с циклом (0 -> 1 -> 2 -> 0)
    int V2 = 3;
    std::vector<std::list<int>> cyclic_graph(V2);
    cyclic_graph[0].push_back(1);
    cyclic_graph[1].push_back(2);
    cyclic_graph[2].push_back(0);

    std::vector<int> order_cyclic = kahn_sort(V2, cyclic_graph);
    if (order_cyclic.empty()) {
        std::cout << "Граф 2 содержит цикл! Топологическая сортировка невозможна.\n\n";
    }

    benchmark_kahn(10000);

    return 0;
}
