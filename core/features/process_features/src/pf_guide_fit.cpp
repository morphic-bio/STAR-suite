// Fits one generating model for guide reads to all cells of a library by maximum likelihood (Monte
// Carlo EM) and reports, for every cell and guide, the fitted probability that the cell carries the
// guide.
//
// UMIs of one cell that differ by one base are merged first when the larger has at least 2n-1
// reads.
//
// Model
//   guide g is in cell c with probability 1-exp(-m_c a_g/G);            m_c: number of guides taken
//   up; a_g: abundance, mean 1 its molecules number NB(mean s_c, shape phi) if present; s_c:
//   capture of the cell background molecules number Poisson(s_c kappa G b_g);                b_g:
//   background composition a molecule read n times: each read shows the molecule's own guide with
//   probability rho, otherwise a background guide; background reads of one UMI come in clumps
//   (Polya urn with concentration t_d, composition b); rho follows a discrete distribution w_d that
//   depends on the depth class d of the UMI. (s_c, m_c) follow a discrete distribution on a grid.
// E step: Gibbs sampling of each UMI's origin guide and of (s_c, m_c). M step: closed form or
// one-dimensional search.
//
#include "pf_guide_fit.h"
#include <exception>
#include <climits>
#include <cstring>
#include <tuple>
#include <mutex>
#include <memory>
#include <cerrno>
#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>
#include <thread>
#include <unordered_map>
#include <vector>
namespace {
using namespace std;
typedef uint64_t U;
typedef vector<double> V;
constexpr int S = 12, M = 12, D = 6, MAX_MOLECULES = 1024, NT = 10, BLOCKS = 256;
const double RHO[] = {0, .02, .05, .1, .15, .2, .3, .4, .5, .6, .7, .8, .9, .97, .999};
const int R = 15;
const double CONC[] = {2, 4, 8, 16, 32, 64, 128, 256, 1024, 8192};
int depth_class(int n) { return n < 2 ? 0 : n < 4 ? 1 : n < 10 ? 2 : n < 20 ? 3 : n < 50 ? 4 : 5; }
struct Entry {
    int g, r;
    double lr;
};
struct Umi {
    int n;
    size_t first;
    int count, k;
    double lr0;
}; // k: origin guide, -1 = origin not among the UMI's guides
struct Cell {
    size_t first, last;
    int s, m;
};
struct Rng {
    mt19937_64 e;
    explicit Rng(U x) {
        seed_seq q{uint32_t(x), uint32_t(x >> 32), 77u};
        e.seed(q);
    }
    double u() { return (e() >> 11) * 0x1.0p-53; }
};

// Parameters, tables and scratch belong to one fit. Never use signgam.
// Only limits of the optional model may skip a fit. Invalid input, numerical
// failures and I/O errors still propagate to the caller.
struct FitLimit {
    const char *status;
    int cell = -1, guide = -1;
};
class GuideFit {
    const int G, threads;
    static double log_gamma(double v) {
        int sign;
        return lgamma_r(v, &sign);
    }
    template <class F> void parallel(size_t n, F fn) {
        atomic<size_t> next{0};
        const size_t step = max<size_t>(1, n / (threads * 16));
        vector<thread> pool;
        vector<exception_ptr> errors(threads);
        try {
            for (int t = 0; t < threads; ++t)
                pool.emplace_back([&, t] {
                    try {
                        for (;;) {
                            size_t a = next.fetch_add(step);
                            if (a >= n)
                                return;
                            for (size_t i = a; i < min(n, a + step); ++i)
                                fn(i, t);
                        }
                    } catch (...) {
                        errors[t] = current_exception();
                        next.store(n);
                    }
                });
        } catch (...) {
            next.store(n);
            for (auto &worker : pool)
                worker.join();
            throw;
        }
        for (auto &worker : pool)
            worker.join();
        for (auto &error : errors)
            if (error)
                rethrow_exception(error);
    }
    // Totals are kept per fixed block of cells and added in block order, so the fit does not depend
    // on the number of threads or on scheduling.
    inline int block_start(int b, int nc) { return int(int64_t(b) * nc / BLOCKS); }
    struct Param {
        V a, b, w, conc, gs, gm, prior;
        double phi, kappa;
    } P; // w: D x R; prior: S x M
    // A guide can win at most one vote per merged UMI that mentions it.
    // Pack each guide separately so a single deep pair does not expand
    // every guide's tables. Allow n + 1 for the predictive ratio.
    int molecule_max = 0;
    vector<size_t> starts;
    // NB and Poisson tables, per s and guide
    vector<double> P1, P0,
        EA;            // [s][g][n], n <= guide limit + 1; EA: expected background molecules given presence
    V PI, T0, Q0, LF0; // PI[m][g]; per (s,m): sums over guides at n = 0
    inline size_t at(int s, int g, int n) { return s * starts.back() + starts[g] + n; }
    inline double f(int s, int m, int g, int n) {
        const double p = PI[m * G + g];
        return p * P1[at(s, g, n)] + (1 - p) * P0[at(s, g, n)];
    }
    inline double weight(int s, int m, int g, int n) {
        return (n + 1) * f(s, m, g, n + 1) / f(s, m, g, n);
    }
    inline double present(int s, int m, int g, int n) {
        return PI[m * G + g] * P1[at(s, g, n)] / f(s, m, g, n);
    }
    void tables() {
        P1.assign(S * starts.back(), 0);
        P0 = P1;
        EA = P1;
        PI.assign(M * G, 0);
        for (int m = 0; m < M; ++m)
            for (int g = 0; g < G; ++g)
                PI[m * G + g] = -expm1(-P.gm[m] * P.a[g] / G);
        parallel(S, [&](int s, int) {
            V nb(molecule_max + 2);
            const double mu = P.gs[s], ph = P.phi;
            for (int n = 0; n <= molecule_max + 1; ++n)
                nb[n] = exp(log_gamma(n + ph) - log_gamma(ph) - log_gamma(n + 1.) +
                            ph * log(ph / (ph + mu)) + n * log(mu / (ph + mu)));
            for (int g = 0; g < G; ++g) {
                const double l = mu * P.kappa * G * P.b[g];
                const int length = int(starts[g + 1] - starts[g]);
                V po(length);
                po[0] = exp(-l);
                for (int n = 1; n < length; ++n)
                    po[n] = l > 700 ? exp(-l + n * log(l) - log_gamma(n + 1.))
                                    : po[n - 1] * l / n;
                for (int n = 0; n < length; ++n) {
                    double t = 0, e = 0;
                    // The background cannot contribute more than the observed
                    // total. Sum its entire conditional support even for deep guides.
                    for (int i = 0; i <= n; ++i) {
                        t += nb[n - i] * po[i];
                        e += i * nb[n - i] * po[i];
                    }
                    P1[at(s, g, n)] = max(t, 1e-290);
                    P0[at(s, g, n)] = max(po[n], 1e-290);
                    EA[at(s, g, n)] = t > 0 ? e / t : 0;
                }
            }
        });
        T0.assign(S * M, 0);
        Q0 = T0;
        LF0 = T0;
        for (int s = 0; s < S; ++s)
            for (int m = 0; m < M; ++m)
                for (int g = 0; g < G; ++g) {
                    T0[s * M + m] += weight(s, m, g, 0);
                    Q0[s * M + m] += present(s, m, g, 0);
                    LF0[s * M + m] += log(f(s, m, g, 0));
                }
    }
    vector<Entry> E;
    vector<Umi> L;
    vector<Cell> C;
    // log likelihood ratio of the reads of a UMI for origin g against background only, for each
    // rho; r reads of g among n
    V LG;
    vector<V> lgb; // log factorials; per class: log_gamma(t b_g + i)
    int rmax = 0;
    double origin_ratio(int n, int r, int g, int d, const V &lgt, const V &lb, double *perrho) {
        double best = -1e300;
        static thread_local V term;
        term.assign(size_t(R) * (r + 1), -1e300);
        for (int j = 0; j <= r; ++j) {
            const double A = LG[r] - LG[j] - LG[r - j] + lgt[n] - lgt[n - j] +
                             lb[offsets[g] + r - j] - lb[offsets[g] + r];
            for (int x = 0; x < R; ++x) {
                const double w = P.w[d * R + x];
                if (w <= 0 || (j && RHO[x] == 0))
                    continue;
                const double t = A + log(w) + (j ? j * log(RHO[x]) : 0) + (n - j) * log1p(-RHO[x]);
                term[size_t(x) * (r + 1) + j] = t;
                if (t > best)
                    best = t;
            }
        }
        double total = 0;
        for (int x = 0; x < R; ++x) {
            double t = 0;
            for (int j = 0; j <= r; ++j) {
                const double z = term[size_t(x) * (r + 1) + j] - best;
                if (z > -40)
                    t += exp(z);
            }
            if (perrho)
                perrho[x] = t;
            total += t;
        }
        return best + log(total);
    }
    vector<V> lgts;
    V make_lgt(double t, int nmax) {
        V v(nmax + 1);
        for (int i = 0; i <= nmax; ++i)
            v[i] = log_gamma(t + i);
        return v;
    }
    // The deepest guide can be rare. Pack only the depths each guide needs.
    vector<size_t> offsets;
    V make_lb(double t) {
        V v(offsets.back());
        for (int g = 0; g < G; ++g)
            for (size_t i = 0; i < offsets[g + 1] - offsets[g]; ++i)
                v[offsets[g] + i] = log_gamma(t * P.b[g] + i);
        return v;
    }
    int nmax = 0;
    void likelihoods() {
        lgts.assign(D, V());
        lgb.assign(D, V());
        parallel(D, [&](int d, int) {
            lgts[d] = make_lgt(P.conc[d], nmax);
            lgb[d] = make_lb(P.conc[d]);
        });
        parallel(L.size(), [&](size_t u, int) {
            Umi &x = L[u];
            const int d = depth_class(x.n);
            double zero = 0;
            for (int k = 0; k < R; ++k)
                zero += P.w[d * R + k] * exp(x.n * log1p(-RHO[k]));
            double best = log(max(zero, 1e-300));
            static thread_local V l;
            l.resize(x.count);
            for (int i = 0; i < x.count; ++i) {
                const Entry &e = E[x.first + i];
                l[i] = origin_ratio(x.n, e.r, e.g, d, lgts[d], lgb[d], nullptr);
                best = max(best, l[i]);
            }
            for (int i = 0; i < x.count; ++i)
                E[x.first + i].lr = exp(l[i] - best);
            x.lr0 = exp(log(max(zero, 1e-300)) - best);
        });
    }
    // One cell: `sweeps` Gibbs sweeps; calls visit(counts, touched) after each
    template <class F>
    void gibbs(int c, int sweeps, Rng &z, vector<int> &n, vector<int> &touched, F visit) {
        Cell &q = C[c];
        touched.clear();
        for (size_t u = q.first; u < q.last; ++u)
            if (L[u].k >= 0 && !n[L[u].k]++)
                touched.push_back(L[u].k);
        double lp[S * M];
        static thread_local V w;
        for (int it = 0; it < sweeps; ++it) {
            touched.erase(remove_if(touched.begin(), touched.end(), [&](int g) { return !n[g]; }),
                          touched.end());
            double best = -1e300;
            for (int s = 0; s < S; ++s)
                for (int m = 0; m < M; ++m) {
                    double l = log(max(P.prior[s * M + m], 1e-12)) + LF0[s * M + m];
                    double prod = 1;
                    for (int g : touched) {
                        const int k = n[g];
                        prod *= f(s, m, g, k) / f(s, m, g, 0);
                        if (prod < 1e-200 || prod > 1e200) {
                            l += log(prod);
                            prod = 1;
                        }
                    }
                    l += log(max(prod, 1e-300));
                    lp[s * M + m] = l;
                    best = max(best, l);
                }
            double t = 0;
            for (double &l : lp)
                t += l = exp(l - best);
            double x = z.u() * t;
            int i = 0;
            while (i < S * M - 1 && (x -= lp[i]) > 0)
                ++i;
            q.s = i / M;
            q.m = i % M;
            double T = T0[i];
            for (int g : touched)
                T += weight(q.s, q.m, g, n[g]) - weight(q.s, q.m, g, 0);
            for (size_t u = q.first; u < q.last; ++u) {
                Umi &y = L[u];
                if (y.k >= 0) {
                    T -= weight(q.s, q.m, y.k, n[y.k]);
                    --n[y.k];
                    T += weight(q.s, q.m, y.k, n[y.k]);
                }
                w.resize(y.count + 1);
                double sum = 0, seen = 0;
                for (int j = 0; j < y.count; ++j) {
                    const Entry &e = E[y.first + j];
                    const double v = weight(q.s, q.m, e.g, n[e.g]);
                    seen += v;
                    sum += w[j] = v * e.lr;
                }
                sum += w[y.count] = max(0., T - seen) * y.lr0;
                double r = z.u() * sum;
                int j = 0;
                while (j < y.count && (r -= w[j]) > 0)
                    ++j;
                if (j == y.count)
                    y.k = -1;
                else {
                    y.k = E[y.first + j].g;
                    T -= weight(q.s, q.m, y.k, n[y.k]);
                    if (!n[y.k]++) {
                        if (find(touched.begin(), touched.end(), y.k) == touched.end())
                            touched.push_back(y.k);
                    }
                    T += weight(q.s, q.m, y.k, n[y.k]);
                }
            }
            visit(n, touched);
        }
        for (int g : touched)
            n[g] = 0;
    }
    double golden(function<double(double)> h, double a, double b) {
        const double r = .6180339887;
        double c = b - r * (b - a), d = a + r * (b - a), fc = h(c), fd = h(d);
        for (int i = 0; i < 40; ++i)
            if (fc < fd) {
                b = d;
                d = c;
                fd = fc;
                c = b - r * (b - a);
                fc = h(c);
            } else {
                a = c;
                c = d;
                fc = fd;
                d = a + r * (b - a);
                fd = h(d);
            }
        return (a + b) / 2;
    }

  public:
    struct Row {
        int g;
        double q, u;
    };
    vector<vector<Row>> rows;
    size_t merged = 0, raw = 0;
    double boundary_mass = 0;
    double shape_delta = 0, background_delta = 0;
    GuideFit(int guides, int workers) : G(guides), threads(workers) {}
    void run(pf_guide_observation *x, size_t size, int nc, const pf_guide_options &options) {
        const int iterations = options.iterations, final_sweeps = PF_GUIDE_SWEEPS;
        const U seed = options.seed;
        sort(x, x + size, [](const auto &a, const auto &b) {
            return tie(a.cell, a.umi, a.guide) < tie(b.cell, b.umi, b.guide);
        });
        offsets.assign(G + 1, 1);
        offsets[0] = 0;
        C.assign(nc, Cell{0, 0, S / 2, M / 2});
        size_t p = 0, supported = 0;
        vector<int> last_cell(G, -1), mentions(G, 0);
        starts.assign(G + 1, 0);
        vector<int> count(G, 0), touched;
        for (int c = 0; c < nc; ++c) {
            struct Raw {
                uint32_t umi;
                int n;
                vector<pair<int, int>> e;
            };
            vector<Raw> v;
            while (p < size && x[p].cell == uint32_t(c)) {
                Raw r{x[p].umi, 0, {}};
                do {
                    const auto &a = x[p++];
                    if (a.guide >= uint32_t(G) || !a.reads || a.reads > uint32_t(INT_MAX - 2 - r.n))
                        throw range_error("invalid guide or UMI read depth");
                    if (last_cell[a.guide] != c) {
                        ++supported;
                        last_cell[a.guide] = c;
                    }
                    r.n += a.reads;
                    r.e.emplace_back(a.guide, a.reads);
                } while (p < size && x[p].cell == uint32_t(c) && x[p].umi == r.umi);
                v.push_back(move(r));
            }
            raw += v.size();
            stable_sort(v.begin(), v.end(), [](const Raw &a, const Raw &b) { return a.n > b.n; });
            unordered_map<uint32_t, size_t> ix;
            for (size_t j = 0; j < v.size(); ++j)
                ix.emplace(v[j].umi, j);
            vector<char> gone(v.size(), 0);
            C[c].first = L.size();
            for (size_t i = 0; i < v.size(); ++i)
                if (!gone[i]) {
                    gone[i] = 1;
                    vector<size_t> todo{i};
                    int n = 0;
                    touched.clear();
                    while (!todo.empty()) {
                        const auto a = todo.back();
                        todo.pop_back();
                        if (v[a].n > INT_MAX - 2 - n)
                            throw range_error("merged UMI too deep");
                        n += v[a].n;
                        for (auto &e : v[a].e) {
                            if (!count[e.first])
                                touched.push_back(e.first);
                            count[e.first] += e.second;
                        }
                        for (int b = 0; b < options.umi_length; ++b)
                            for (uint32_t y = 1; y < 4; ++y) {
                                auto hit = ix.find(v[a].umi ^ (y << (2 * b)));
                                if (hit != ix.end() && !gone[hit->second] &&
                                    v[a].n >= 2LL * v[hit->second].n - 1) {
                                    gone[hit->second] = 1;
                                    todo.push_back(hit->second);
                                    ++merged;
                                }
                            }
                    }
                    Umi u{n, E.size(), 0, -1, 0};
                    int top = 0;
                    sort(touched.begin(), touched.end());
                    for (int g : touched) {
                        if (++mentions[g] > MAX_MOLECULES)
                            throw FitLimit{"molecule_limit", c, g};
                        starts[g + 1] = max(starts[g + 1], size_t(mentions[g]) + 2);
                        molecule_max = max(molecule_max, mentions[g]);
                        E.push_back({g, count[g], 1});
                        ++u.count;
                        offsets[g + 1] = max(offsets[g + 1], size_t(count[g]) + 1);
                        rmax = max(rmax, count[g]);
                        if (count[g] > top) {
                            top = count[g];
                            u.k = g;
                        }
                        count[g] = 0;
                    }
                    nmax = max(nmax, n);
                    L.push_back(u);
                }
            C[c].last = L.size();
            for (size_t i = C[c].first; i < C[c].last; ++i)
                for (int j = 0; j < L[i].count; ++j)
                    mentions[E[L[i].first + j].g] = 0;
        }
        for (int g = 0; g < G; ++g)
            starts[g + 1] = starts[g] + max<size_t>(2, starts[g + 1]);
        // Even assigning a distinct origin to every observed cell/guide pair
        // would require capture beyond the fitted grid in this library.
        if (L.size() > 61.44 * supported)
            throw FitLimit{"capture_grid_limit"};
        if (p != size)
            throw range_error("guide cell index outside cell list");
        for (int g = 0; g < G; ++g)
            offsets[g + 1] += offsets[g];
        vector<pair<double, double>> trace;
        LG.resize(max(nmax, rmax) + 2);
        for (size_t i = 0; i < LG.size(); ++i)
            LG[i] = log_gamma(i + 1.);
        P.a.assign(G, 1);
        P.b.assign(G, 1. / G);
        P.w.assign(D * R, 1. / R);
        P.conc.assign(D, 64);
        P.phi = 1;
        P.kappa = .02;
        P.prior.assign(S * M, 1. / (S * M));
        for (int s = 0; s < S; ++s)
            P.gs.push_back(.03 * pow(2., s));
        for (int m = 0; m < M; ++m)
            P.gm.push_back(.5 * pow(1.75, m));
        {
            V r(G, .5);
            for (auto &u : L)
                for (int i = 0; i < u.count; ++i)
                    r[E[u.first + i].g] += 1;
            double t = 0;
            for (double y : r)
                t += y;
            for (int g = 0; g < G; ++g) {
                P.b[g] = r[g] / t;
                P.a[g] = G * r[g] / t;
            }
        }
        struct Stat {
            V present, other, w, hs;
            V prior;
            V nb;
            double amb, cap;
            V h;
        };
        for (int it = 0; it < iterations; ++it) {
            tables();
            likelihoods();
            vector<Stat> st(BLOCKS);
            for (auto &s : st) {
                s.present.assign(G, 0);
                s.other.assign(G, 0);
                s.w.assign(D * R, 0);
                s.prior.assign(S * M, 0);
                s.nb.assign(S * (molecule_max + 1), 0);
                s.amb = s.cap = 0;
            }
            vector<vector<int>> ns(threads, vector<int>(G, 0)), ts(threads);
            const int keep = 3, burn = it ? 2 : 20;
            parallel(BLOCKS, [&](int b, int t) {
                Stat &s = st[b];
                for (int c = block_start(b, nc); c < block_start(b + 1, nc); ++c) {
                    Rng z(seed * 1000003 + U(it) * 100000007 + c);
                    int k = 0;
                    gibbs(c, burn + keep, z, ns[t], ts[t],
                          [&](vector<int> &n, vector<int> &touched) {
                              if (++k <= burn)
                                  return;
                              const Cell &q = C[c];
                              const int i = q.s * M + q.m;
                              s.prior[i] += 1;
                              s.cap += P.gs[q.s];
                              double zero = Q0[i];
                              for (int g : touched) {
                                  const double pz = present(q.s, q.m, g, 0);
                                  zero -= pz;
                                  const int v = n[g];
                                  const double y = present(q.s, q.m, g, v), amb = EA[at(q.s, g, v)];
                                  s.present[g] += y - pz;
                                  s.amb += (1 - y) * v + y * amb;
                                  const int real = max(0, int(lround(v - amb)));
                                  s.nb[q.s * (molecule_max + 1) + real] += y;
                              }
                              s.nb[q.s * (molecule_max + 1)] += zero;
                          });
                    double per[R];
                    for (size_t u = C[c].first; u < C[c].last; ++u) {
                        const Umi &y = L[u];
                        const int d = depth_class(y.n);
                        if (y.k < 0) {
                            double t = 0;
                            for (int k = 0; k < R; ++k)
                                t += per[k] = P.w[d * R + k] * exp(y.n * log1p(-RHO[k]));
                            for (int k = 0; k < R; ++k)
                                s.w[d * R + k] += per[k] / t;
                        }
                        for (int j = 0; j < y.count; ++j) {
                            const Entry &e = E[y.first + j];
                            if (e.g != y.k) {
                                s.other[e.g] += 1;
                                continue;
                            }
                            origin_ratio(y.n, e.r, e.g, d, lgts[d], lgb[d], per);
                            double t = 0;
                            for (double v : per)
                                t += v;
                            for (int k = 0; k < R; ++k)
                                s.w[d * R + k] += per[k] / t;
                        }
                    }
                }
            });
            Stat s = st[0];
            for (int t = 1; t < BLOCKS; ++t) {
                auto add = [](V &a, const V &b) {
                    for (size_t i = 0; i < a.size(); ++i)
                        a[i] += b[i];
                };
                add(s.present, st[t].present);
                add(s.other, st[t].other);
                add(s.w, st[t].w);
                add(s.prior, st[t].prior);
                add(s.nb, st[t].nb);
                s.amb += st[t].amb;
                s.cap += st[t].cap;
            }
            // abundance: expected number of cells carrying g against the model's
            {
                V expect(G, 0), unseen(G, 0);
                for (int i = 0; i < S * M; ++i)
                    if (s.prior[i])
                        for (int g = 0; g < G; ++g) {
                            expect[g] += s.prior[i] * PI[(i % M) * G + g];
                            unseen[g] += s.prior[i] * present(i / M, i % M, g, 0);
                        }
                double t = 0;
                for (int g = 0; g < G; ++g) {
                    P.a[g] *= min(2., max(.5, (s.present[g] + unseen[g]) / expect[g]));
                    P.a[g] = max(P.a[g], 1e-6);
                    t += P.a[g];
                }
                for (double &y : P.a)
                    y *= G / t;
            }
            {
                double t = 0;
                for (double &y : s.prior)
                    t += y += .01;
                for (int i = 0; i < S * M; ++i)
                    P.prior[i] = s.prior[i] / t;
            }
            {
                double t = 0;
                for (int g = 0; g < G; ++g)
                    t += s.other[g] + .5;
                for (int g = 0; g < G; ++g)
                    P.b[g] = (s.other[g] + .5) / t;
            }
            for (int d = 0; d < D; ++d) {
                double t = 0;
                for (int k = 0; k < R; ++k)
                    t += s.w[d * R + k] + .01;
                for (int k = 0; k < R; ++k)
                    P.w[d * R + k] = (s.w[d * R + k] + .01) / t;
            }
            P.kappa = max(1e-7, s.amb / (s.cap * G));
            P.phi = exp(golden(
                [&](double lp) {
                    const double ph = exp(lp);
                    double t = 0;
                    for (int i = 0; i < S; ++i)
                        for (int n = 0; n <= molecule_max; ++n)
                            if (const double h = s.nb[i * (molecule_max + 1) + n]; h > 0)
                                t -= h * (log_gamma(n + ph) - log_gamma(ph) +
                                          ph * log(ph / (ph + P.gs[i])) +
                                          n * log(P.gs[i] / (ph + P.gs[i])));
                    return t;
                },
                log(.05), log(50.)));
            if (it % 3 == 2)
                for (int d = 1; d < D;
                     ++d) { // clump concentration, from up to 8,000 UMIs per depth class
                    vector<size_t> pick;
                    for (size_t u = 0; u < L.size(); ++u)
                        if (depth_class(L[u].n) == d)
                            pick.push_back(u);
                    if (pick.size() < 200)
                        continue;
                    Rng z(seed + it * 10 + d);
                    for (size_t i = 0; i < pick.size() && i < 8000; ++i)
                        swap(pick[i], pick[i + size_t(z.u() * (pick.size() - i))]);
                    pick.resize(min<size_t>(pick.size(), 8000));
                    V score(NT, 0);
                    parallel(NT, [&](int i, int) {
                        const double t = CONC[i];
                        const V lt = make_lgt(t, nmax), lb = make_lb(t);
                        double sum = 0;
                        for (size_t u : pick) {
                            const Umi &y = L[u];
                            double l = lt[0] - lt[y.n];
                            for (int j = 0; j < y.count; ++j) {
                                const Entry &e = E[y.first + j];
                                l += lb[offsets[e.g] + e.r] - lb[offsets[e.g]];
                                if (e.g == y.k)
                                    l += origin_ratio(y.n, e.r, e.g, d, lt, lb, nullptr);
                            }
                            if (y.k < 0) {
                                double q = 0;
                                for (int k = 0; k < R; ++k)
                                    q += P.w[d * R + k] * exp(y.n * log1p(-RHO[k]));
                                l += log(max(q, 1e-300));
                            }
                            sum += l;
                        }
                        score[i] = sum;
                    });
                    P.conc[d] = CONC[max_element(score.begin(), score.end()) - score.begin()];
                    if (d == 1)
                        P.conc[0] = P.conc[1];
                }

            trace.emplace_back(P.phi, P.kappa);
        }
        const auto &last = trace.back(), &previous = trace[trace.size() > 6 ? trace.size() - 6 : 0];
        shape_delta = last.first - previous.first;
        background_delta = last.second - previous.second;
        tables();
        likelihoods();
        for (int m = 0; m < M; ++m)
            boundary_mass += P.prior[(S - 1) * M + m];
        rows.resize(nc);
        vector<vector<int>> ns(threads, vector<int>(G, 0)), ts(threads);
        parallel(nc, [&](int c, int t) {
            Rng z(seed * 1000003 + U(999) * 100000007 + c);
            V q(G, 0), u(G, 0);
            vector<int> cand;
            vector<char> in(G, 0);
            for (size_t i = C[c].first; i < C[c].last; ++i) {
                const auto &y = L[i];
                for (int j = 0; j < y.count; ++j) {
                    int g = E[y.first + j].g;
                    if (!in[g]) {
                        in[g] = 1;
                        cand.push_back(g);
                    }
                }
            }
            const int burn = 30;
            int k = 0;
            gibbs(c, burn + final_sweeps, z, ns[t], ts[t], [&](auto &n, auto &) {
                if (++k <= burn)
                    return;
                const Cell &y = C[c];
                for (int g : cand) {
                    q[g] += present(y.s, y.m, g, n[g]);
                    u[g] += present(y.s, y.m, g, 0);
                }
            });
            sort(cand.begin(), cand.end());
            for (int g : cand)
                rows[c].push_back({g, q[g] / final_sweeps, u[g] / final_sweeps});
        });
    }
    void parameters(FILE *o) const {
        fprintf(o, "shape\t%g\nbackground\t%g\n", P.phi, P.kappa);
        for (int d = 0; d < D; ++d) {
            fprintf(o, "class%d\tclump %g\trho", d, P.conc[d]);
            for (int k = 0; k < R; ++k)
                fprintf(o, "\t%.4f", P.w[d * R + k]);
            fprintf(o, "\n");
        }
        for (int s = 0; s < S; ++s) {
            fprintf(o, "capture %.3f", P.gs[s]);
            for (int m = 0; m < M; ++m)
                fprintf(o, "\t%.4f", P.prior[s * M + m]);
            fprintf(o, "\n");
        }
        for (int g = 0; g < G; ++g)
            fprintf(o, "guide%d\t%.5f\t%.7f\n", g, P.a[g], P.b[g]);
    }
};

template <class Fn> void write_file(const string &path, Fn fn) {
    unique_ptr<FILE, decltype(&fclose)> file(fopen(path.c_str(), "w"), fclose);
    if (!file)
        throw runtime_error("cannot open " + path);
    fn(file.get());
    if (ferror(file.get()) || fclose(file.release()))
        throw runtime_error("cannot write " + path);
}
double presence(const GuideFit::Row &r) {
    if (!isfinite(r.q) || !isfinite(r.u) || r.u >= 1 || r.u < 0 || r.q < 0 || r.q > 1)
        throw range_error("undefined fitted guide probability");
    return max(0., (r.q - r.u) / (1 - r.u));
}
} // namespace
static int fit_guides(const char *directory, int cells, int guides,
                             pf_guide_observation *data, size_t size,
                             const pf_guide_options *options, uint16_t min_counts,
                             const vector<string> *labels, const char *const *names) {
    try {
        if (!directory || !options || cells <= 0 || guides <= 0 || guides > INT_MAX / M ||
            (!data && size) || options->iterations < 1 || options->iterations > 100000 ||
            options->workers < 1 || options->umi_length < 1 || options->umi_length > 16)
            throw invalid_argument("invalid guide input, settings or missing called cells");
        const string dir = string(directory) + "/";
        for (const char *name :
             {"presence.mtx", "probability.mtx", "guide_model.tsv", "soft_summary.tsv"})
            if (remove((dir + name).c_str()) && errno != ENOENT)
                throw runtime_error("cannot clear old fitted files");
        const auto &o = *options;
        GuideFit fit(guides, min(o.workers, BLOCKS));
        const char *status = cells < PF_GUIDE_MIN_CELLS ? "too_few_cells"
                             : !size                    ? "no_guide_reads"
                                                        : "fitted";
        size_t entries = 0, kept = 0;
        int limit_cell = -1, limit_guide = -1;
        if (cells >= PF_GUIDE_MIN_CELLS && size) {
            try {
                fit.run(data, size, cells, o);
            } catch (const FitLimit &limit) {
                status = limit.status;
                limit_cell = limit.cell;
                limit_guide = limit.guide;
                fprintf(stderr, "[pf-soft] WARNING: %s fit skipped (%s)", directory, status);
                if (limit_cell >= 0) {
                    fprintf(stderr, " cell %d guide %d exceed 1024 merged UMIs",
                            limit_cell + 1, limit_guide + 1);
                    if (labels && names)
                        fprintf(stderr, " (%s, %s)", labels->at(limit_cell).c_str(), names[limit_guide]);
                } else {
                    fprintf(stderr, " mean exceeds 61.44 merged UMIs per observed cell/guide");
                }
                fprintf(stderr, "\n");
            }
        }
        if (strcmp(status, "fitted") == 0) {
            for (const auto &cell : fit.rows)
                for (const auto &r : cell) {
                    ++entries;
                    kept += presence(r) > .01;
                }
            for (bool adjusted : {false, true}) {
                write_file(dir + (adjusted ? "presence.mtx" : "probability.mtx"), [&](FILE *fp) {
                    fprintf(fp, "%%%%MatrixMarket matrix coordinate real general\n%d %d %zu\n",
                            guides, cells, adjusted ? kept : entries);
                    for (int c = 0; c < cells; ++c)
                        for (const auto &r : fit.rows[c]) {
                            double value = adjusted ? presence(r) : r.q;
                            if (!adjusted || value > .01)
                                fprintf(fp, "%d %d %.17g\n", r.g + 1, c + 1, value);
                        }
                });
            }
            write_file(dir + "guide_model.tsv", [&](FILE *fp) { fit.parameters(fp); });
        } else {
            // write_support has grouped these votes, but this entry point can
            // also be called directly with unsorted observations.
            fit.raw = 0;
            if (size)
                sort(data, data + size, [](const auto &a, const auto &b) {
                    return tie(a.cell, a.umi) < tie(b.cell, b.umi);
                });
            for (size_t i = 0; i < size; ++i)
                fit.raw += !i || data[i].cell != data[i - 1].cell || data[i].umi != data[i - 1].umi;
            if (!size || cells < PF_GUIDE_MIN_CELLS)
                fprintf(stderr, "[pf-soft] fit skipped (%s), %d called cells, minimum %d\n", status,
                        cells, PF_GUIDE_MIN_CELLS);
        }
        write_file(dir + "soft_summary.tsv", [&](FILE *fp) {
            fprintf(fp,
                    "rule\t%s\nstatus\t%s\nseed\t%llu\niterations\t%d\nsweeps\t%d\ncells\t%"
                    "d\nguides\t%d\nmin_counts\t%u\n",
                    PF_SOFT_GUIDE_RULE, status, (unsigned long long)o.seed, o.iterations,
                    PF_GUIDE_SWEEPS, cells, guides, min_counts);
            fprintf(fp, "raw_umis\t%zu\nminimum_cells\t%d\n", fit.raw, PF_GUIDE_MIN_CELLS);
            if (limit_cell >= 0)
                fprintf(fp, "cell_column\t%d\nguide_row\t%d\n", limit_cell + 1, limit_guide + 1);
            if (!fit.rows.empty())
                fprintf(
                    fp,
                    "merged_umis\t%zu\nfitted_umis\t%zu\nentries\t%zu\npresence_entries\t%"
                    "zu\nshape_delta\t%.17g\nbackground_delta\t%.17g\ncapture_upper_mass\t%.17g\n",
                    fit.merged, fit.raw - fit.merged, entries, kept, fit.shape_delta,
                    fit.background_delta, fit.boundary_mass);
            else
                fprintf(fp, "merged_umis\tNA\nfitted_umis\tNA\n");
        });
        return 0;
    } catch (const exception &e) {
        fprintf(stderr, "[pf-soft] %s\n", e.what());
        return -1;
    }
}

// STAR can receive the RNA calls after feature assignment. Keep only aggregate
// counts on disk in that case. No read sequences or quality strings are needed.
namespace {
struct Share {
    uint32_t cell, guide, reads;
    uint64_t total;
};
void write_support(const string &dir, int cells, int guides, vector<pf_guide_observation> &obs,
                   uint16_t floor) {
    vector<Share> shares;
    sort(obs.begin(), obs.end(),
         [](const auto &a, const auto &b) { return tie(a.cell, a.umi) < tie(b.cell, b.umi); });
    for (size_t a = 0, b; a < obs.size(); a = b) {
        uint64_t total = 0;
        for (b = a; b < obs.size() && obs[b].cell == obs[a].cell && obs[b].umi == obs[a].umi; ++b)
            total += obs[b].reads;
        if (total > floor)
            for (size_t i = a; i < b; ++i)
                shares.push_back({obs[i].cell, obs[i].guide, obs[i].reads, total});
    }
    sort(shares.begin(), shares.end(), [](const auto &a, const auto &b) {
        return tie(a.cell, a.guide, a.total, a.reads) < tie(b.cell, b.guide, b.total, b.reads);
    });
    size_t nnz = 0;
    for (size_t i = 0; i < shares.size(); ++i)
        nnz += !i || shares[i].cell != shares[i - 1].cell || shares[i].guide != shares[i - 1].guide;
    for (string name : {"expected", "reads", "umis"}) {
        write_file(dir + "/" + name + ".mtx", [&](FILE *out) {
            fprintf(out, "%%%%MatrixMarket matrix coordinate %s general\n%d %d %zu\n",
                    name == "expected" ? "real" : "integer", guides, cells, nnz);
            for (size_t a = 0, b; a < shares.size(); a = b) {
                double sum = 0;
                uint64_t reads = 0;
                for (b = a; b < shares.size() && shares[b].cell == shares[a].cell &&
                            shares[b].guide == shares[a].guide;
                     ++b) {
                    sum += double(shares[b].reads) / shares[b].total;
                    reads += shares[b].reads;
                }
                fprintf(out, "%u %u ", shares[a].guide + 1, shares[a].cell + 1);
                if (name == "expected")
                    fprintf(out, "%.17g\n", sum);
                else
                    fprintf(out, "%llu\n", (unsigned long long)(name == "reads" ? reads : b - a));
            }
        });
    }
}
} // namespace
extern "C" int pf_fit_guides(const char *directory, int cells, int guides,
                             pf_guide_observation *data, size_t size,
                             const pf_guide_options *options, uint16_t min_counts) {
    return fit_guides(directory, cells, guides, data, size, options, min_counts, nullptr, nullptr);
}

extern "C" int pf_finish_guides(const char *source, const char *directory,
                                const char *const *labels, size_t nc, const char *const *names,
                                int guides) {
    try {
        if (!nc || nc > INT_MAX || !labels || !source || !directory || !names || guides < 1)
            throw invalid_argument(
                "a nonempty list of called guide cells and features is required");
        vector<string> cells;
        for (size_t i = 0; i < nc; ++i) {
            if (!labels[i])
                throw invalid_argument("missing barcode");
            cells.emplace_back(labels[i]);
        }
        sort(cells.begin(), cells.end());
        unordered_map<string, uint32_t> ids;
        for (size_t i = 0; i < nc; ++i) {
            if (cells[i].empty() || cells[i].size() > 16 || !ids.emplace(cells[i], i).second)
                throw runtime_error("invalid or duplicate guide barcode");
        }
        string dir(directory);
        ifstream file(source, ios::binary);
        pf_guide_evidence e{};
        if (!file.read((char *)&e, sizeof(e)) || e.guides != unsigned(guides) ||
            e.min_counts > UINT16_MAX)
            throw runtime_error("missing or inconsistent guide evidence");
        vector<pf_guide_observation> obs;
        for (uint64_t i = 0; i < e.records; ++i) {
            pf_guide_vote r{};
            if (!file.read((char *)&r, sizeof(r)) || r.barcode[16] || !r.reads ||
                r.guide >= e.guides)
                throw runtime_error("incomplete guide votes");
            auto id = ids.find(r.barcode);
            if (id != ids.end())
                obs.push_back({id->second, r.umi, r.guide, r.reads});
        }
        if (file.peek() != EOF || file.bad())
            throw runtime_error("invalid guide vote length");
        file.close();
        write_file(dir + "/barcodes.txt", [&](FILE *fp) {
            for (auto &bc : cells)
                fprintf(fp, "%s\n", bc.c_str());
        });
        write_file(dir + "/features.txt", [&](FILE *fp) {
            for (int i = 0; i < guides; ++i)
                fprintf(fp, "%s\n", names[i]);
        });
        write_support(dir, nc, guides, obs, e.min_counts);
        if (fit_guides(directory, int(nc), guides, obs.data(), obs.size(), &e.options,
                       e.min_counts, &cells, names))
            return -1;
        if (remove(source))
            throw runtime_error("cannot remove temporary guide votes");
        return 0;
    } catch (const exception &e) {
        fprintf(stderr, "[pf-soft] %s\n", e.what());
        return -1;
    }
}
