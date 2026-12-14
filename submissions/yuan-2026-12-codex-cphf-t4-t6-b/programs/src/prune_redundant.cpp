// Exact, bounded redundant-row pruning. Compile with -O3 -std=c++17 -pthread.
// Usage: prune_redundant t k v seconds input output threads
// Only improved arrays are written. An exact checker must still check every output.
// A complete singleton-count pass certifies each nonessential row is individually
// removable. That immediately supplies a saved one-row improvement. Larger
// simultaneous removals are checked again by a complete coverage pass.
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <functional>
#include <iostream>
#include <limits>
#include <memory>
#include <mutex>
#include <numeric>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <unordered_set>
#include <utility>
#include <vector>
#include <unistd.h>

using Clock = std::chrono::steady_clock;
using Time = Clock::time_point;
using Row = std::vector<uint16_t>;
using Array = std::vector<Row>;

static bool expired(Time until) { return Clock::now() >= until; }
static double remaining(Time until) {
    return std::chrono::duration<double>(until - Clock::now()).count();
}
static std::string trim(const std::string &s) {
    const auto first = s.find_first_not_of(" \t\r\n\f\v");
    if (first == std::string::npos) return {};
    return s.substr(first, s.find_last_not_of(" \t\r\n\f\v") - first + 1);
}

static Array read_array(const std::string &path, int k, int v,
                        std::vector<std::string> &comments) {
    std::ifstream input(path);
    if (!input) throw std::runtime_error("Cannot read input: " + path);
    Array rows;
    std::string line;
    size_t line_number = 0;
    while (std::getline(input, line)) {
        ++line_number;
        line = trim(line);
        if (line.empty()) continue;
        if (line.front() == '#') { comments.push_back(line); continue; }
        std::istringstream stream(line);
        std::vector<std::string> tokens;
        for (std::string token; stream >> token;) tokens.push_back(token);
        if (tokens.size() == 1 && v <= 10 && k > 1 && int(tokens[0].size()) == k) {
            std::string compact = tokens[0];
            tokens.clear();
            for (char c : compact) tokens.emplace_back(1, c);
        }
        if (int(tokens.size()) != k)
            throw std::runtime_error("Wrong row width at line " + std::to_string(line_number));
        Row row;
        row.reserve(k);
        for (const auto &token : tokens) {
            if (token == "*") { row.push_back(0); continue; }
            if (token.empty() || !std::all_of(token.begin(), token.end(),
                    [](char c) { return c >= '0' && c <= '9'; }))
                throw std::runtime_error("Non-integer symbol at line " + std::to_string(line_number));
            const unsigned long value = std::stoul(token);
            if (value >= static_cast<unsigned long>(v))
                throw std::runtime_error("Symbol outside alphabet at line " + std::to_string(line_number));
            row.push_back(static_cast<uint16_t>(value));
        }
        rows.push_back(std::move(row));
    }
    if (rows.empty()) throw std::runtime_error("Empty array");
    if (rows.size() > std::numeric_limits<uint32_t>::max())
        throw std::runtime_error("Too many rows");
    return rows;
}

static void save_array(const std::string &path, const Array &rows,
                       const std::vector<std::string> &comments, int t, int k, int v,
                       size_t original_rows, const char *proof) {
    const std::string temporary = path + ".tmp." + std::to_string(getpid());
    try {
        std::ofstream output(temporary, std::ios::trunc);
        if (!output) throw std::runtime_error("Cannot create temporary output: " + temporary);
        for (const auto &comment : comments) output << comment << '\n';
        output << "# Exact redundant-row pruning: CA(" << rows.size() << ';' << t
               << ',' << k << ',' << v << "), original N=" << original_rows
               << "; C++ proof=" << proof << "; recheck with an exact checker\n";
        for (const auto &row : rows) {
            for (int c = 0; c < k; ++c) output << (c ? " " : "") << row[c];
            output << '\n';
        }
        output.close();
        if (!output) throw std::runtime_error("Failed writing output: " + temporary);
        if (std::rename(temporary.c_str(), path.c_str()) != 0)
            throw std::runtime_error("Cannot atomically replace output: " + path);
    } catch (...) {
        std::remove(temporary.c_str());
        throw;
    }
}

// Prefix codes are reused down the combination tree. The two workers own all
// scratch storage and take disjoint first-column subtrees.
class Scan {
public:
    struct Worker {
        int id;
        uint64_t sets = 0;
        std::vector<std::vector<uint32_t>> prefix;
        std::vector<uint32_t> count, owner;
        Worker(int index, int t, size_t n, uint32_t full)
            : id(index), prefix(t, std::vector<uint32_t>(n)), count(full), owner(full) {}
    };
    using Visit = std::function<void(Worker &, const std::vector<uint32_t> &)>;
    enum Result { COMPLETE, TIMEOUT, STOPPED };

    Scan(const Array &rows, int strength, int columns, int alphabet,
         uint32_t tuples, int workers, Time until)
        : t(strength), k(columns), v(alphabet), n(rows.size()), full(tuples),
          threads(workers), deadline(until), columns_data(k, std::vector<uint16_t>(n)) {
        for (int c = 0; c < k; ++c)
            for (size_t r = 0; r < n; ++r) columns_data[c][r] = rows[r][c];
    }

    Result run(const Visit &visit) {
        auto work = [&](int id) {
            Worker scratch(id, t, n, full);
            std::function<void(int, int)> descend = [&](int start, int depth) {
                if (cancel.load(std::memory_order_relaxed)) return;
                for (int c = start; c <= k - (t - depth); ++c) {
                    if (cancel.load(std::memory_order_relaxed)) return;
                    auto &next = scratch.prefix[depth];
                    const auto &previous = scratch.prefix[depth - 1];
                    const auto &column = columns_data[c];
                    for (size_t r = 0; r < n; ++r) next[r] = previous[r] * v + column[r];
                    if (depth + 1 == t) {
                        if ((scratch.sets & 31U) == 0 && expired(deadline)) {
                            timed_out.store(true); cancel.store(true); return;
                        }
                        ++scratch.sets;
                        visit(scratch, next);
                    } else {
                        descend(c + 1, depth + 1);
                    }
                }
            };
            while (!cancel.load(std::memory_order_relaxed)) {
                const int first = next_first.fetch_add(1);
                if (first > k - t) break;
                if (expired(deadline)) { timed_out.store(true); cancel.store(true); break; }
                for (size_t r = 0; r < n; ++r) scratch.prefix[0][r] = columns_data[first][r];
                if (t == 1) { ++scratch.sets; visit(scratch, scratch.prefix[0]); }
                else descend(first + 1, 1);
            }
            sets.fetch_add(scratch.sets);
        };
        std::vector<std::thread> pool;
        for (int id = 1; id < threads; ++id) pool.emplace_back(work, id);
        work(0);
        for (auto &worker : pool) worker.join();
        return timed_out.load() ? TIMEOUT : (cancel.load() ? STOPPED : COMPLETE);
    }

    void stop() { cancel.store(true); }
    uint64_t visited() const { return sets.load(); }

private:
    int t, k, v;
    size_t n;
    uint32_t full;
    int threads;
    Time deadline;
    std::vector<std::vector<uint16_t>> columns_data;
    std::atomic<int> next_first{0};
    std::atomic<bool> cancel{false}, timed_out{false};
    std::atomic<uint64_t> sets{0};
};

static bool verify(const Array &rows, int t, int k, int v, uint32_t full,
                   int threads, Time deadline) {
    std::atomic<bool> valid{true};
    Scan scan(rows, t, k, v, full, threads, deadline);
    const auto status = scan.run([&](Scan::Worker &worker, const auto &codes) {
        std::fill(worker.count.begin(), worker.count.end(), 0);
        for (uint32_t code : codes) worker.count[code] = 1;
        if (std::find(worker.count.begin(), worker.count.end(), 0) != worker.count.end()) {
            valid.store(false); scan.stop();
        }
    });
    return valid.load() && status == Scan::COMPLETE;
}

struct Essential {
    bool complete = false, all_essential = false, invalid = false;
    std::vector<unsigned char> fixed;
    std::vector<uint64_t> priority;
};

static Essential find_essential(const Array &rows, int t, int k, int v,
                                uint32_t full, int threads, Time deadline) {
    Essential result;
    const size_t n = rows.size();
    auto marked = std::make_unique<std::atomic<unsigned char>[]>(n);
    for (size_t r = 0; r < n; ++r) marked[r].store(0);
    std::atomic<size_t> marked_count{0};
    std::atomic<bool> invalid{false};
    std::vector<std::vector<unsigned char>> local_marked(threads, std::vector<unsigned char>(n));
    std::vector<std::vector<uint64_t>> scores(threads, std::vector<uint64_t>(n));
    Scan scan(rows, t, k, v, full, threads, deadline);
    const auto status = scan.run([&](Scan::Worker &worker, const auto &codes) {
        std::fill(worker.count.begin(), worker.count.end(), 0);
        for (size_t r = 0; r < n; ++r) {
            ++worker.count[codes[r]];
            worker.owner[codes[r]] = static_cast<uint32_t>(r);
        }
        auto &seen = local_marked[worker.id];
        for (uint32_t tuple = 0; tuple < full; ++tuple) {
            if (!worker.count[tuple]) { invalid.store(true); scan.stop(); return; }
            if (worker.count[tuple] != 1) continue;
            const uint32_t row = worker.owner[tuple];
            if (!seen[row]) {
                seen[row] = 1;
                if (!marked[row].exchange(1)) marked_count.fetch_add(1);
            }
        }
        if (marked_count.load() == n) { scan.stop(); return; }
        auto &score = scores[worker.id];
        for (size_t r = 0; r < n; ++r) {
            const uint32_t count = worker.count[codes[r]];
            if (count > 1 && count <= 8) score[r] += 64 / count;
        }
    });
    result.invalid = invalid.load();
    result.all_essential = marked_count.load() == n;
    result.complete = !result.invalid && status == Scan::COMPLETE;
    result.fixed.resize(n);
    result.priority.assign(n, 0);
    for (size_t r = 0; r < n; ++r) {
        result.fixed[r] = marked[r].load();
        for (int id = 0; id < threads; ++id) result.priority[r] += scores[id][r];
    }
    return result;
}

static int popcount(uint64_t mask) { return __builtin_popcountll(mask); }

// Each candidate-only tuple class is an exact keep-at-least-one constraint.
// Small candidate sets retain all unique masks for repeated greedy deletion.
// A bounded streaming hitting set remains safe when storing masks is too costly.
static std::vector<unsigned char> choose_kept(
        const Array &rows, const Essential &essential, const std::vector<int> &candidates,
        int t, int k, int v, uint32_t full, int threads, Time deadline) {
    constexpr int plans = 4;
    constexpr size_t mask_limit_per_worker = 500000;
    const int m = static_cast<int>(candidates.size());
    std::vector<int> index(rows.size(), -1);
    for (int i = 0; i < m; ++i) index[candidates[i]] = i;
    std::unique_ptr<std::atomic<unsigned char>[]> kept[plans];
    std::vector<double> priorities[plans];
    std::mutex plan_mutex[plans];
    std::mt19937_64 random(0x91dfe26cabULL + rows.size());
    for (int p = 0; p < plans; ++p) {
        kept[p] = std::make_unique<std::atomic<unsigned char>[]>(m);
        priorities[p].resize(m);
        for (int i = 0; i < m; ++i) {
            kept[p][i].store(0);
            const double jitter = double(random() >> 11) / double(uint64_t(1) << 53);
            priorities[p][i] = p == plans - 1 ? jitter :
                essential.priority[candidates[i]] * (p ? 0.7 + jitter * 0.6 : 1.0) + jitter;
        }
    }
    std::vector<std::unordered_set<uint64_t>> masks(threads);
    std::atomic<bool> mask_overflow{false};
    std::vector<std::vector<int>> heads(threads, std::vector<int>(full));
    std::vector<std::vector<int>> links(threads, std::vector<int>(m));
    std::vector<std::vector<unsigned char>> fixed(threads, std::vector<unsigned char>(full));
    Scan scan(rows, t, k, v, full, threads, deadline);
    const auto status = scan.run([&](Scan::Worker &worker, const auto &codes) {
        auto &head = heads[worker.id];
        auto &next = links[worker.id];
        auto &has_fixed = fixed[worker.id];
        std::fill(head.begin(), head.end(), -1);
        std::fill(has_fixed.begin(), has_fixed.end(), 0);
        for (size_t r = 0; r < rows.size(); ++r) {
            const int candidate = index[r];
            if (candidate < 0) has_fixed[codes[r]] = 1;
            else { next[candidate] = head[codes[r]]; head[codes[r]] = candidate; }
        }
        for (uint32_t tuple = 0; tuple < full; ++tuple) {
            if (has_fixed[tuple]) continue;
            if (head[tuple] < 0) throw std::logic_error("Missing input tuple after verified pass");
            if (m <= 64 && !mask_overflow.load(std::memory_order_relaxed)) {
                uint64_t mask = 0;
                for (int i = head[tuple]; i >= 0; i = next[i]) mask |= uint64_t(1) << i;
                auto &local = masks[worker.id];
                if (local.size() < mask_limit_per_worker) local.insert(mask);
                else mask_overflow.store(true);
            }
            for (int p = 0; p < plans; ++p) {
                bool covered = false;
                int best = head[tuple];
                for (int i = head[tuple]; i >= 0; i = next[i]) {
                    if (kept[p][i].load(std::memory_order_relaxed)) { covered = true; break; }
                    if (priorities[p][i] > priorities[p][best]) best = i;
                }
                if (covered) continue;
                std::lock_guard<std::mutex> guard(plan_mutex[p]);
                for (int i = head[tuple]; i >= 0; i = next[i])
                    if (kept[p][i].load(std::memory_order_relaxed)) { covered = true; break; }
                if (!covered) kept[p][best].store(1, std::memory_order_relaxed);
            }
        }
    });
    if (status != Scan::COMPLETE) return {}; // Partial constraints cannot justify a batch deletion.
    std::vector<unsigned char> best(m, 1);
    int best_count = m;
    for (int p = 0; p < plans; ++p) {
        int count = 0;
        for (int i = 0; i < m; ++i) count += kept[p][i].load();
        if (count < best_count) {
            best_count = count;
            for (int i = 0; i < m; ++i) best[i] = kept[p][i].load();
        }
    }
    if (m <= 64 && !mask_overflow.load()) {
        std::unordered_set<uint64_t> unique;
        for (auto &local : masks) unique.insert(local.begin(), local.end());
        std::vector<uint64_t> constraints(unique.begin(), unique.end());
        std::sort(constraints.begin(), constraints.end(), [](uint64_t a, uint64_t b) {
            const int ac = popcount(a), bc = popcount(b);
            return ac != bc ? ac < bc : a < b;
        });
        std::vector<int> order(m);
        std::iota(order.begin(), order.end(), 0);
        const uint64_t all = m == 64 ? ~uint64_t(0) : (uint64_t(1) << m) - 1;
        for (int trial = 0; trial < 12 && !expired(deadline); ++trial) {
            if (!trial) std::sort(order.begin(), order.end(), [&](int a, int b) {
                return essential.priority[candidates[a]] < essential.priority[candidates[b]];
            });
            else std::shuffle(order.begin(), order.end(), random);
            uint64_t keep = all;
            for (int row : order) {
                const uint64_t without = keep & ~(uint64_t(1) << row);
                bool valid = true;
                size_t checked = 0;
                for (uint64_t constraint : constraints) {
                    if (!(without & constraint)) { valid = false; break; }
                    if ((++checked & 65535U) == 0 && expired(deadline)) { valid = false; break; }
                }
                if (valid) keep = without;
                if (expired(deadline)) break;
            }
            if (popcount(keep) < best_count) {
                best_count = popcount(keep);
                for (int i = 0; i < m; ++i) best[i] = (keep >> i) & 1U;
            }
        }
    }
    return best;
}

static Array retain_rows(const Array &rows, const std::vector<int> &candidates,
                         const std::vector<unsigned char> &kept) {
    std::vector<unsigned char> remove(rows.size(), 0);
    for (size_t i = 0; i < candidates.size(); ++i) remove[candidates[i]] = !kept[i];
    Array output;
    output.reserve(rows.size());
    for (size_t r = 0; r < rows.size(); ++r) if (!remove[r]) output.push_back(rows[r]);
    return output;
}

int main(int argc, char **argv) {
    try {
        if (argc != 8) throw std::runtime_error(
            "Usage: prune_redundant t k v seconds input output threads (1..2)");
        const int t = std::stoi(argv[1]), k = std::stoi(argv[2]), v = std::stoi(argv[3]);
        const double seconds = std::stod(argv[4]);
        const int threads = std::stoi(argv[7]);
        if (t < 1 || t > k || t > 10 || v < 2 || v > 65535 || threads < 1 || threads > 2 ||
                !(seconds > 0) || !std::isfinite(seconds))
            throw std::runtime_error("Invalid t,k,v,seconds,threads");
        if (std::string(argv[5]) == argv[6]) throw std::runtime_error("Input and output must differ");
        uint64_t full64 = 1;
        for (int d = 0; d < t; ++d) {
            if (full64 > std::numeric_limits<uint32_t>::max() / uint64_t(v))
                throw std::runtime_error("v^t exceeds 32-bit tuple codes");
            full64 *= v;
        }
        std::vector<std::string> comments;
        Array current = read_array(argv[5], k, v, comments);
        const size_t original_n = current.size();
        if (current.size() < full64) throw std::runtime_error("Input N < v^t, invalid covering array");
        const uint32_t full = static_cast<uint32_t>(full64);
        const auto started = Clock::now();
        const auto deadline = started + std::chrono::duration_cast<Clock::duration>(
            std::chrono::duration<double>(seconds));
        size_t saved_n = original_n;
        int iteration = 0;
        while (!expired(deadline)) {
            const auto pass_started = Clock::now();
            Essential essential = find_essential(current, t, k, v, full, threads, deadline);
            const double pass_seconds = std::chrono::duration<double>(Clock::now() - pass_started).count();
            if (essential.invalid) throw std::runtime_error("Exact scan found invalid input/current array");
            if (essential.all_essential) {
                std::cout << "NO_REMOVABLE_ROWS N=" << current.size() << '\n'; break;
            }
            if (!essential.complete) { std::cout << "BUDGET_INITIAL_PASS\n"; break; }
            std::vector<int> candidates;
            for (size_t r = 0; r < current.size(); ++r)
                if (!essential.fixed[r]) candidates.push_back(static_cast<int>(r));
            if (candidates.empty()) break;
            std::cout << "PASS " << ++iteration << " N=" << current.size()
                      << " candidates=" << candidates.size() << " seconds=" << pass_seconds << std::endl;

            // This deletion is already exactly certified by the completed count
            // pass: every tuple hit by this row had another covering row.
            std::vector<unsigned char> single(candidates.size(), 1);
            single[0] = 0;
            Array next = retain_rows(current, candidates, single);
            save_array(argv[6], next, comments, t, k, v, original_n, "all-tuple singleton counts");
            saved_n = next.size();
            std::cout << "SAVED N=" << saved_n << " removed=" << original_n - saved_n << std::endl;

            // Reserve a complete final scan. If planning expires, the earlier
            // one-row improvement remains saved and fully certified.
            const double reserve = std::max(0.05, pass_seconds * 1.2);
            if (remaining(deadline) > reserve * 2.1 && candidates.size() > 1) {
                const auto planning_deadline = deadline - std::chrono::duration_cast<Clock::duration>(
                    std::chrono::duration<double>(reserve));
                auto kept = choose_kept(current, essential, candidates, t, k, v, full,
                                        threads, planning_deadline);
                if (!kept.empty()) {
                    Array proposed = retain_rows(current, candidates, kept);
                    if (proposed.size() < next.size() &&
                            verify(proposed, t, k, v, full, threads, deadline)) {
                        next = std::move(proposed);
                        save_array(argv[6], next, comments, t, k, v, original_n, "full final coverage scan");
                        saved_n = next.size();
                        std::cout << "SAVED N=" << saved_n << " removed=" << original_n - saved_n << std::endl;
                    }
                }
            }
            current = std::move(next);
            if (remaining(deadline) < std::max(0.05, pass_seconds * 1.1)) break;
        }
        const double elapsed = std::chrono::duration<double>(Clock::now() - started).count();
        std::cout << "PRUNE_COMPLETE original=" << original_n << " saved=" << saved_n
                  << " removed=" << original_n - saved_n << " elapsed=" << elapsed
                  << " output=" << (saved_n < original_n ? argv[6] : "NONE") << std::endl;
        return 0;
    } catch (const std::exception &error) {
        std::cerr << "PRUNE_ERROR " << error.what() << '\n';
        return 2;
    }
}
