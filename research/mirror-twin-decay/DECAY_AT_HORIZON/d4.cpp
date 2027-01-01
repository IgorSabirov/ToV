// Hold out complete initial words. Each trie node is an exact observed history.
#define main legacy_main
#include "r130_base.cpp"
#undef main
#include <map>
#include <tuple>
#include <cstdint>

static int validation_fold(int word, bool cyclic_group) {
    if (cyclic_group) {
        int rotated = word;
        int reverse = ((word & 15) << 12) | ((word & 240) << 4) | ((word >> 4) & 240) | ((word >> 12) & 15);
        word = std::min(word,reverse);
        for (int i = 1; i < 4; ++i) {
            rotated = ((rotated << 4) & 0xffff) | (rotated >> 12);
            reverse = ((reverse << 4) & 0xffff) | (reverse >> 12);
            word = std::min(word, std::min(rotated,reverse));
        }
    }
    uint64_t hash = uint64_t(word) + 0x9e3779b97f4a7c15ULL;
    hash = (hash ^ (hash >> 30)) * 0xbf58476d1ce4e5b9ULL;
    hash = (hash ^ (hash >> 27)) * 0x94d049bb133111ebULL;
    return (hash ^ (hash >> 31)) % 5;
}

struct History {
    int tick, degree, length, parent_id, initial_degree;
};

int main(int argc, char** argv) {
    if (argc != 3) {
        std::cerr << "Usage: histories word|cyclic output.csv\n";
        return 1;
    }
    const std::string scheme(argv[1]);
    if (scheme != "word" && scheme != "cyclic") return 1;
    std::map<std::tuple<int,int,int>,int> trie;
    std::vector<History> histories{{-1,-1,-1,-1,-1}};
    using Counts = std::array<std::array<int,2>,5>;
    std::vector<Counts> tally(1);
    for (int word = 0; word < 65536; ++word) {
        Ring ring = {{{0,0,0}, word >> 12}, {{1,1,0}, (word >> 8) & 15},
                     {{1,0,1}, (word >> 4) & 15}, {{0,1,1}, word & 15}};
        int parent = 0;
        int initial_degree = -1;
        const int fold = validation_fold(word, scheme == "cyclic");
        for (int tick = 0; tick < 50; ++tick) {
            const int degree = indegree(Q(ring, tick % 2, true), FREE);
            const int length = ring.size();
            if (tick == 0) initial_degree = degree;
            auto [where, inserted] = trie.emplace(std::make_tuple(parent,degree,length),histories.size());
            const int id = where->second;
            if (inserted) {
                histories.push_back({tick,degree,length,parent,initial_degree});
                tally.emplace_back(Counts{});
            }
            auto next = choices(ring, FREE);
            auto& cell = tally[id][fold];
            ++cell[0];
            if (next.empty()) {
                ++cell[1];
                break;
            }
            ring = Q(next.front(), tick % 2);
            parent = id;
        }
    }
    std::ofstream out(argv[2]);
    out << "t,p,length,previous_p,previous_length,p0,history,fold,n,fail\n";
    for (size_t id = 1; id < histories.size(); ++id) {
        const auto h = histories[id];
        const auto prev = histories[h.parent_id];
        for (int fold = 0; fold < 5; ++fold) {
            const auto cell=tally[id][fold];
            if (cell[0]) {
                out << h.tick << ',' << h.degree << ',' << h.length << ',' << prev.degree
                    << ',' << prev.length << ',' << h.initial_degree << ',' << id << ','
                    << fold << ',' << cell[0] << ',' << cell[1] << '\n';
            }
        }
    }
    return !out;
}
