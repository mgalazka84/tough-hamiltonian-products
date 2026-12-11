// Read one short graph6 record per line, such as the output of nauty geng -q -C.
// Output the counts of all graphs, nontraceable graphs, and 1-tough nontraceable graphs.
#include <algorithm>
#include <array>
#include <bit>
#include <iostream>
#include <stdexcept>
#include <string>

class Graph {
    int order;
    unsigned all_vertices;
    std::array<unsigned, 10> neighbors{};

    bool extends_to_spanning_path(int vertex, unsigned unused) const {
        if (unused == 0) return true;
        unsigned choices = neighbors[vertex] & unused;
        while (choices) {
            unsigned next = choices & -choices;
            if (extends_to_spanning_path(std::countr_zero(next), unused ^ next))
                return true;
            choices ^= next;
        }
        return false;
    }

    int number_of_components(unsigned vertices) const {
        int count = 0;
        while (vertices) {
            ++count;
            unsigned queue = vertices & -vertices;
            vertices ^= queue;
            while (queue) {
                unsigned next = queue & -queue;
                queue ^= next;
                unsigned reached = neighbors[std::countr_zero(next)] & vertices;
                vertices ^= reached;
                queue |= reached;
            }
        }
        return count;
    }

public:
    explicit Graph(const std::string& code) {
        order = static_cast<int>(code.at(0)) - 63;
        if (order < 3 || order > 10)
            throw std::invalid_argument("expected a graph of order 3 through 10");
        size_t required = 1 + (order * (order - 1) / 2 + 5) / 6;
        if (code.size() != required)
            throw std::invalid_argument("unexpected graph6 record length");
        all_vertices = (1u << order) - 1;
        int offset = 0;
        for (int j = 1; j < order; ++j) {
            for (int i = 0; i < j; ++i, ++offset) {
                unsigned byte = static_cast<unsigned>(code[1 + offset / 6]) - 63;
                if (byte > 63) throw std::invalid_argument("invalid graph6 byte");
                if (byte & (1u << (5 - offset % 6))) {
                    neighbors[i] |= 1u << j;
                    neighbors[j] |= 1u << i;
                }
            }
        }
    }

    bool traceable() const {
        for (int start = 0; start < order; ++start) {
            if (extends_to_spanning_path(start, all_vertices ^ (1u << start)))
                return true;
        }
        return false;
    }

    bool one_tough() const {
        for (unsigned removed = 0; removed < all_vertices; ++removed) {
            int deleted = std::popcount(removed);
            // At most order - deleted components can survive.
            if (2 * deleted >= order) continue;
            if (number_of_components(all_vertices ^ removed) > std::max(1, deleted))
                return false;
        }
        return true;
    }
};

int main() {
    unsigned long long examined = 0, nontraceable = 0, tough_nontraceable = 0;
    try {
        for (std::string code; std::getline(std::cin, code);) {
            if (!code.empty() && code.back() == '\r') code.pop_back();
            if (code.empty() || code == ">>graph6<<") continue;
            Graph graph(code);
            ++examined;
            if (graph.traceable()) continue;
            ++nontraceable;
            if (graph.one_tough()) {
                ++tough_nontraceable;
                std::cerr << code << '\n';
            }
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
    std::cout << examined << ' ' << nontraceable << ' ' << tough_nontraceable << '\n';
}
