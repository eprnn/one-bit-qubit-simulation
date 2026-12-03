#if __has_include(<boost/multiprecision/cpp_int.hpp>) && !defined(FLOW_USE_GMP)
#include <boost/multiprecision/cpp_int.hpp>
using Integer = boost::multiprecision::cpp_int;
#else
#include <gmpxx.h>
using Integer = mpz_class;
#endif
#include <algorithm>
#include <iostream>
#include <limits>
#include <queue>
#include <stdexcept>
#include <string>
#include <vector>

struct Arc {
    int to, next;
    Integer remaining;
};

class Network {
    std::vector<int> head, level, cursor;
    std::vector<Arc> arcs;

    bool levels(int source, int sink) {
        std::fill(level.begin(), level.end(), -1);
        std::queue<int> queue;
        queue.push(source);
        level[source] = 0;
        while (!queue.empty()) {
            int u = queue.front();
            queue.pop();
            for (int i = head[u]; i != -1; i = arcs[i].next) {
                const Arc& e = arcs[i];
                if (e.remaining > 0 && level[e.to] == -1) {
                    level[e.to] = level[u] + 1;
                    queue.push(e.to);
                }
            }
        }
        return level[sink] >= 0;
    }

    Integer push(int u, int sink, const Integer& limit) {
        if (u == sink) return limit;
        for (int& i = cursor[u]; i != -1; i = arcs[i].next) {
            Arc& e = arcs[i];
            if (e.remaining == 0 || level[e.to] != level[u] + 1) continue;
            const Integer sent = push(e.to, sink, std::min(limit, e.remaining));
            if (sent != 0) {
                e.remaining -= sent;
                arcs[i ^ 1].remaining += sent;
                return sent;
            }
        }
        return 0;
    }

public:
    Network(int n, int m) : head(n, -1), level(n), cursor(n) {
        arcs.reserve(static_cast<size_t>(m) * 2);
    }

    void add(int u, int v, const Integer& cap) {
        int i = static_cast<int>(arcs.size());
        arcs.push_back({v, head[u], cap});
        head[u] = i;
        arcs.push_back({u, head[v], 0});
        head[v] = i + 1;
    }

    void solve(int source, int sink, bool witness) {
        Integer bound = 0, value = 0;
        for (int i = head[source]; i != -1; i = arcs[i].next)
            bound += arcs[i].remaining;
        while (levels(source, sink)) {
            cursor = head;
            for (;;) {
                Integer sent = push(source, sink, bound);
                if (sent == 0) break;
                value += sent;
            }
        }
        std::cout << "FLOW " << value << "\nREACH";
        for (size_t u = 0; u < level.size(); ++u)
            if (level[u] >= 0) std::cout << ' ' << u;
        if (witness) {
            std::cout << "\nUSED";
            for (size_t i = 1; i < arcs.size(); i += 2)
                std::cout << ' ' << arcs[i].remaining;
        }
        std::cout << '\n';
    }
};

Integer decimal(const std::string& text) {
    Integer result = 0;
    for (char c : text) {
        if (c < '0' || c > '9') throw std::runtime_error("invalid decimal capacity");
        result *= 10;
        result += c - '0';
    }
    return result;
}

int main(int argc, char** argv) {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    try {
        bool witness = argc == 2 && std::string(argv[1]) == "--witness";
        if (argc != 1 && !witness) throw std::runtime_error("usage: flow [--witness]");
        int n, m, source, sink;
        if (!(std::cin >> n >> m >> source >> sink) || n < 2 || m < 0 ||
            m > std::numeric_limits<int>::max()/2 || source < 0 || source >= n ||
            sink < 0 || sink >= n || source == sink) throw std::runtime_error("invalid header");
        Network graph(n, m);
        std::string token;
        for (int i = 0; i < m; ++i) {
            int u, v;
            if (!(std::cin >> u >> v >> token) || u < 0 || u >= n || v < 0 || v >= n)
                throw std::runtime_error("invalid arc");
            graph.add(u, v, decimal(token));
        }
        if (std::cin >> token) throw std::runtime_error("unexpected trailing data");
        graph.solve(source, sink, witness);
    } catch (const std::exception& e) {
        std::cerr << "flow: " << e.what() << '\n';
        return 1;
    }
}
