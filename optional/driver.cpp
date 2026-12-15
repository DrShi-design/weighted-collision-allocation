// Executes the unmodified archived WarpX pair kernel with controlled random inputs.
// This is a serial kernel harness, not the installed full-cell WarpX runtime.
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>
#include "UpdateMomentumPerezElastic.H"
using V = std::array<double, 3>;
double dot(V a, V b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
V minusv(V a, V b) {
    for (int k = 0; k < 3; k++)
        a[k] -= b[k];
    return a;
}
double kin(V u) {
    double q = dot(u, u);
    return q / (std::sqrt(1 + q) + 1);
}
struct State {
    int n;
    std::vector<V> u;
    std::vector<double> w, x, xc, phi;
    V P{};
    double K = 0, X = 0, C = 0, D = 0, mu = 0, meanphi = 0, Sphi = 0, rest = 0, beta = 0;
    State(int count) : n(count), u(n), w(n), x(n), xc(n), phi(n) {}
    void init(double restin, double betain) {
        rest = restin;
        beta = betain;
        double xm = 0, S = 0;
        for (int i = 0; i < n; i++) {
            xm += w[i] * x[i];
            mu += w[i] * u[i][0];
            K += w[i] * kin(u[i]);
            for (int k = 0; k < 3; k++)
                P[k] += w[i] * u[i][k];
            phi[i] = kin(u[i]) + beta * u[i][2];
            meanphi += w[i] * phi[i];
        }
        for (int i = 0; i < n; i++) {
            xc[i] = x[i] - xm;
            X += w[i] * xc[i] * xc[i];
            C += w[i] * xc[i] * u[i][0];
            S += w[i] * (u[i][0] - mu) * (u[i][0] - mu);
            Sphi += w[i] * (phi[i] - meanphi) * (phi[i] - meanphi);
        }
        D = X * S - C * C;
        if (!(D > 0 && Sphi > 0))
            throw std::runtime_error("Degenerate input observable");
    }
    std::array<double, 2> change(const std::vector<V> &v) const {
        double dmu = 0, dM = 0, dC = 0, dSphi = 0, dmeanphi = 0;
        for (int i = 0; i < n; i++) {
            V du = minusv(v[i], u[i]);
            dmu += w[i] * du[0];
            dM += w[i] * (2 * u[i][0] * du[0] + du[0] * du[0]);
            dC += w[i] * xc[i] * du[0];
            double dk = (2 * dot(u[i], du) + dot(du, du)) /
                        (std::sqrt(1 + dot(v[i], v[i])) + std::sqrt(1 + dot(u[i], u[i])));
            double dp = dk + beta * du[2];
            dmeanphi += w[i] * dp;
            dSphi += w[i] * (2 * (phi[i] - meanphi) * dp + dp * dp);
        }
        double dD = X * (dM - 2 * mu * dmu - dmu * dmu) - 2 * C * dC - dC * dC;
        dSphi -= dmeanphi * dmeanphi;
        double a = dD / D, b = dSphi / Sphi;
        if (a <= -1 || b <= -1)
            throw std::runtime_error("Nonpositive variance");
        return {a / (std::sqrt(1 + a) + 1), b / (std::sqrt(1 + b) + 1)};
    }
    bool correct(const std::vector<V> &v, std::vector<V> &out, double guard) const {
        std::vector<int> core(n);
        double mass = 0, Kneed = K;
        V Pneed = P, bar{};
        int count = 0;
        for (int i = 0; i < n; i++) {
            core[i] = (kin(u[i]) * rest < 20 && kin(v[i]) * rest < guard);
            if (core[i]) {
                mass += w[i];
                count++;
                for (int k = 0; k < 3; k++)
                    bar[k] += w[i] * v[i][k];
            } else {
                Kneed -= w[i] * kin(v[i]);
                for (int k = 0; k < 3; k++)
                    Pneed[k] -= w[i] * v[i][k];
            }
        }
        out = v;
        if (count < 2)
            return false;
        V target{};
        for (int k = 0; k < 3; k++) {
            target[k] = Pneed[k] / mass;
            bar[k] /= mass;
        }
        double margin = Kneed - mass * kin(target);
        if (margin < 0)
            return false;
        std::vector<V> dev(n);
        double var = 0;
        for (int i = 0; i < n; i++) {
            dev[i] = minusv(v[i], bar);
            if (core[i])
                var += .5 * w[i] * dot(dev[i], dev[i]);
        }
        auto eval = [&](double alpha) {
            double f = -Kneed, df = 0;
            for (int i = 0; i < n; i++)
                if (core[i]) {
                    V a{};
                    for (int k = 0; k < 3; k++)
                        a[k] = target[k] + alpha * dev[i][k];
                    f += w[i] * kin(a);
                    df += w[i] * dot(a, dev[i]) / std::sqrt(1 + dot(a, a));
                }
            return std::array<double, 2>{f, df};
        };
        double lo = 0, hi = 1;
        for (int it = 0; it < 30 && eval(hi)[0] < 0; it++)
            hi *= 2;
        if (eval(hi)[0] < 0)
            return false;
        double alpha = std::clamp(std::sqrt(std::max(margin, 0.) / std::max(var, 1e-300)), lo, hi);
        double tol = 8 * std::numeric_limits<double>::epsilon() * K;
        for (int it = 0; it < 64; it++) {
            auto z = eval(alpha);
            if (std::abs(z[0]) <= tol)
                break;
            if (z[0] < 0)
                lo = alpha;
            else
                hi = alpha;
            double a = alpha - z[0] / std::max(z[1], 1e-300);
            if (!(a > lo && a < hi) || !std::isfinite(a))
                a = .5 * (lo + hi);
            alpha = a;
        }
        if (std::abs(eval(alpha)[0]) > tol)
            return false;
        for (int i = 0; i < n; i++)
            if (core[i]) {
                for (int k = 0; k < 3; k++)
                    out[i][k] = target[k] + alpha * dev[i][k];
                if (kin(out[i]) * rest >= 50) {
                    out = v;
                    return false;
                }
            }
        return true;
    }
};
V add(V a, V b) {
    for (int k = 0; k < 3; k++)
        a[k] += b[k];
    return a;
}
V sub(V a, V b) {
    for (int k = 0; k < 3; k++)
        a[k] -= b[k];
    return a;
}
V mul(V a, double s) {
    for (auto &x : a)
        x *= s;
    return a;
}
struct IncrementResult {
    std::vector<V> du;
    bool accepted = true;
    double energyResidual = 0;
};
double kchange(V u, V du) {
    return (2 * dot(u, du) + dot(du, du)) /
           (std::sqrt(1 + dot(u, u)) + std::sqrt(1 + dot(add(u, du), add(u, du))));
}
// Local helpers do not change the archived library.
std::array<double, 2> incremental_change(const State &z, const std::vector<V> &du) {
    double dm = 0, dM = 0, dC = 0, dS = 0, dmean = 0;
    for (int i = 0; i < z.n; i++) {
        dm += z.w[i] * du[i][0];
        dM += z.w[i] * (2 * z.u[i][0] * du[i][0] + du[i][0] * du[i][0]);
        dC += z.w[i] * z.xc[i] * du[i][0];
        double de = kchange(z.u[i], du[i]) + z.beta * du[i][2];
        dmean += z.w[i] * de;
        dS += z.w[i] * (2 * (z.phi[i] - z.meanphi) * de + de * de);
    }
    double dD = z.X * (dM - 2 * z.mu * dm - dm * dm) - 2 * z.C * dC - dC * dC;
    dS -= dmean * dmean;
    double a = dD / z.D, b = dS / z.Sphi;
    return {a / (std::sqrt(1 + a) + 1), b / (std::sqrt(1 + b) + 1)};
}
IncrementResult correct_increment(const State &z, const std::vector<V> &du, double guard) {
    IncrementResult result{du, true, 0};
    std::vector<int> core(z.n);
    int count = 0;
    double mass = 0;
    V U{}, Pc{}, Pn{};
    for (int i = 0; i < z.n; i++) {
        core[i] =
            kin(z.u[i]) * z.rest < 20 && (kin(z.u[i]) + kchange(z.u[i], du[i])) * z.rest < guard;
        if (core[i]) {
            count++;
            mass += z.w[i];
            U = add(U, mul(z.u[i], z.w[i]));
            Pc = add(Pc, mul(du[i], z.w[i]));
        } else
            Pn = add(Pn, mul(du[i], z.w[i]));
    }
    if (count < 2 || mass <= 0) {
        result.accepted = false;
        return result;
    }
    U = mul(U, 1 / mass);
    Pc = mul(Pc, 1 / mass);
    Pn = mul(Pn, 1 / mass);
    std::vector<V> y(z.n), dev(z.n), candidate(z.n);
    for (int i = 0; i < z.n; i++) {
        y[i] = sub(z.u[i], U);
        dev[i] = add(y[i], sub(du[i], Pc));
    }
    auto evaluate = [&](double deltaAlpha, bool store) {
        double F = 0, dF = 0, absolute = 0;
        for (int i = 0; i < z.n; i++) {
            V d = core[i] ? sub(add(mul(y[i], deltaAlpha), mul(sub(du[i], Pc), 1 + deltaAlpha)), Pn)
                          : du[i];
            double change = kchange(z.u[i], d);
            F += z.w[i] * change;
            absolute += z.w[i] * std::abs(change);
            if (core[i]) {
                V v = add(z.u[i], d);
                dF += z.w[i] * dot(v, dev[i]) / std::sqrt(1 + dot(v, v));
            }
            if (store)
                candidate[i] = d;
        }
        return std::array<double, 3>{F, dF, absolute};
    };
    double lo = -1, hi = 1;
    if (evaluate(lo, false)[0] > 0) {
        result.accepted = false;
        return result;
    }
    for (int it = 0; it < 30 && evaluate(hi, false)[0] < 0; it++)
        hi = 2 * hi + 1;
    if (evaluate(hi, false)[0] < 0) {
        result.accepted = false;
        return result;
    }
    double da = 0;
    bool converged = false;
    for (int it = 0; it < 80; it++) {
        auto q = evaluate(da, false);
        double tolerance = 64 * std::numeric_limits<double>::epsilon() * std::max(q[2], 1e-300);
        if (std::abs(q[0]) <= tolerance) {
            converged = true;
            break;
        }
        if (q[0] < 0)
            lo = da;
        else
            hi = da;
        double proposal = da - q[0] / q[1];
        if (!(proposal > lo && proposal < hi) || !std::isfinite(proposal))
            proposal = .5 * (lo + hi);
        da = proposal;
    }
    auto q = evaluate(da, true);
    result.energyResidual = q[0];
    if (!converged) {
        result.accepted = false;
        return result;
    }
    for (int i = 0; i < z.n; i++)
        if (core[i] && (kin(z.u[i]) + kchange(z.u[i], candidate[i])) * z.rest >= 50) {
            result.accepted = false;
            return result;
        }
    result.du = candidate;
    return result;
}

#include <numeric>
int main(int argc, char **argv) {
    if (argc != 7)
        return 3;
    std::ifstream in(argv[1]), alloc(argv[2]);
    int cells = 0, p = 0;
    double c = 0, e = 0, m = 0, eps = 0, ne = 0, logL = 0;
    in >> cells >> p >> c >> e >> m >> eps >> ne >> logL;
    if (!in || !alloc || cells < 1 || p != 64 || c <= 0 || m <= 0 || ne <= 0)
        return 2;
    int histories = 128;
    double h = std::stod(argv[4]), dt = h * 1e-12;
    int obs = std::stoi(argv[6]);
    if (obs < 0 || obs > 1 || h <= 0)
        return 2;
    PhysConst::epsilon_0 = eps;
    double cap = 1 / (ne * std::pow(4 * MathConst::pi * ne / 3, -1. / 3)),
           gb = 1 + 300e6 / (m * c * c / e), bb = std::sqrt(1 - 1 / (gb * gb));
    std::mt19937_64 rng(std::stoull(argv[5]));
    auto rnd = [&]() { return (double(rng() >> 11) + .5) / 9007199254740992.; };
    std::ofstream out(argv[3]);
    if (!out)
        return 2;
    out << std::setprecision(17)
        << "cell,r,mean_rate_ps,failed,max_rel_energy_res,max_abs_p,exclusions\n";
    for (int i = 0; i < cells; i++) {
        int r = 0;
        alloc >> r;
        if (!alloc || r < 1 || r > 10000 || p != 64)
            return 4;
        int n = p * r;
        State z(n);
        std::vector<int> perm(n);
        std::iota(perm.begin(), perm.end(), 0);
        for (int a = 0; a < p; a++) {
            double w, x;
            V u;
            in >> w >> x >> u[0] >> u[1] >> u[2];
            if (!in)
                return 5;
            for (int k = a * r; k < (a + 1) * r; k++) {
                z.w[k] = w / r;
                z.x[k] = x;
                z.u[k] = u;
            }
        }
        z.init(m * c * c / e, bb);
        int failures = 0, exc = 0;
        double total = 0, er = 0, pr = 0;
        std::array<std::vector<V>, 2> du{std::vector<V>(n), std::vector<V>(n)};
        for (int rep = 0; rep < histories; rep++) {
            std::shuffle(perm.begin(), perm.end(), rng);
            for (int j = 0; j < n; j += 2) {
                int a = perm[j], b = perm[j + 1];
                std::array<double, 4> v{rnd(), rnd(), rnd(), rnd()};
                for (int s = 0; s < 2; s++) {
                    V u1 = mul(z.u[a], c), u2 = mul(z.u[b], c);
                    amrex::RandomEngine eng;
                    eng.values = {std::fmod(v[1] + .5 * s, 1.), v[2], v[3], v[0]};
                    eng.count = 0;
                    UpdateMomentumPerezElastic(
                        u1[0], u1[1], u1[2], u2[0], u2[1], u2[2], -e, m, z.w[a], -e, m, z.w[b],
                        ne * (n - 1) * std::max(z.w[a], z.w[b]), cap, logL, 1., BOBYLEV, dt, eng);
                    du[s][a] = sub(mul(u1, 1 / c), z.u[a]);
                    du[s][b] = sub(mul(u2, 1 / c), z.u[b]);
                }
            }
            for (int s = 0; s < 2; s++) {
                auto v = correct_increment(z, du[s], 20.);
                failures += !v.accepted;
                double dk = 0;
                V dp{};
                bool crossed = false;
                for (int k = 0; k < n; k++) {
                    dk += z.w[k] * kchange(z.u[k], v.du[k]);
                    dp = add(dp, mul(v.du[k], z.w[k]));
                    if (!crossed && kin(z.u[k]) * z.rest < 20 &&
                        kin(add(z.u[k], du[s][k])) * z.rest >= 20)
                        crossed = true;
                }
                exc += crossed;
                er = std::max(er, std::abs(dk) / z.K);
                pr = std::max(pr, std::sqrt(dot(dp, dp)));
                total += incremental_change(z, v.du)[obs] * (.5 / h);
            }
        }
        if (!std::isfinite(total))
            return 6;
        out << i << ',' << r << ',' << total / histories << ',' << failures << ',' << er << ','
            << pr << ',' << exc << '\n';
    }
    return 0;
}
