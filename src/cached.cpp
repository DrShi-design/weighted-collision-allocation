// Independently integrated relativistic pair diffusion and correction derivatives.
// No upstream code is included, linked, or modified. u=p/(m c).
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
using V = std::array<double, 3>;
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
    for (double &x : a)
        x *= s;
    return a;
}
double dot(V a, V b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
double norm(V a) { return std::sqrt(dot(a, a)); }
V cross(V a, V b) {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}
// Fixed parent state. The energy observable uses the laboratory boost.
struct Cell {
    double betaLab = 0, Senergy = 0, meanEnergy = 0;
    std::vector<double> energy;
    std::vector<V> energyGrad;
    void initEnergy(double rest) {
        double gb = 1 + 300e6 / rest;
        betaLab = std::sqrt(1 - 1 / (gb * gb));
        energy.resize(n);
        energyGrad.resize(n);
        for (int i = 0; i < n; i++) {
            energy[i] = dot(u[i], u[i]) / (gam[i] + 1) + betaLab * u[i][2];
            meanEnergy += w[i] * energy[i];
            energyGrad[i] = grad[i];
            energyGrad[i][2] += betaLab;
        }
        for (int i = 0; i < n; i++)
            Senergy += w[i] * (energy[i] - meanEnergy) * (energy[i] - meanEnergy);
    }
    double energyFirst(const std::vector<V> &b) const {
        double v = 0;
        for (int i = 0; i < n; i++)
            v += 2 * w[i] * (energy[i] - meanEnergy) * dot(energyGrad[i], b[i]);
        return v;
    }
    // Coefficient of t^2 in S(u+t*b+t^2*q), and squared first derivative.
    std::array<double, 3> energySecond(const std::vector<V> &b, const std::vector<V> &q) const {
        double v = 0, meanFirst = 0;
        for (int i = 0; i < n; i++) {
            double d = dot(energyGrad[i], b[i]);
            meanFirst += w[i] * d;
            v += w[i] * (d * d +
                         (energy[i] - meanEnergy) * (2 * dot(energyGrad[i], q[i]) + hess(i, b[i])));
        }
        double d = energyFirst(b);
        return {v - meanFirst * meanFirst, d * d, v};
    }
    int n;
    std::vector<double> w, x, gam, xc;
    std::vector<V> u, y, grad;
    std::vector<int> core;
    double mass = 0, den = 0, mu = 0, X = 0, C = 0, D = 0;
    V U{};
    Cell(int nn) : n(nn), w(n), x(n), gam(n), xc(n), u(n), y(n), grad(n), core(n) {}
    void init(double rest_eV) {
        double xm = 0, S = 0;
        for (int i = 0; i < n; i++) {
            gam[i] = std::sqrt(1 + dot(u[i], u[i]));
            grad[i] = mul(u[i], 1 / gam[i]);
            double K = dot(u[i], u[i]) / (gam[i] + 1) * rest_eV;
            core[i] = (K < 20);
            if (core[i]) {
                mass += w[i];
                U = add(U, mul(u[i], w[i]));
            }
            xm += w[i] * x[i];
            mu += w[i] * u[i][0];
        }
        if (mass <= 0)
            throw std::runtime_error("Empty initial core");
        U = mul(U, 1 / mass);
        for (int i = 0; i < n; i++) {
            y[i] = sub(u[i], U);
            if (core[i])
                den += w[i] * dot(grad[i], y[i]);
            xc[i] = x[i] - xm;
            X += w[i] * xc[i] * xc[i];
            S += w[i] * (u[i][0] - mu) * (u[i][0] - mu);
            C += w[i] * xc[i] * u[i][0];
        }
        D = X * S - C * C;
        if (!(den > 0 && D > 0))
            throw std::runtime_error("Degenerate initial state");
    }
    double hess(int i, V z) const {
        return dot(z, z) / gam[i] - std::pow(dot(u[i], z), 2) / (gam[i] * gam[i] * gam[i]);
    }
    void project(const std::vector<V> &b, std::vector<V> &j, std::vector<V> &q, bool second) const {
        V pb{}, pcb{};
        for (int i = 0; i < n; i++) {
            pb = add(pb, mul(b[i], w[i]));
            if (core[i])
                pcb = add(pcb, mul(b[i], w[i]));
        }
        V shift = mul(pb, -1 / mass), bar = mul(pcb, 1 / mass);
        double a1 = 0;
        for (int i = 0; i < n; i++)
            a1 += w[i] * dot(grad[i], core[i] ? add(b[i], shift) : b[i]);
        a1 = -a1 / den;
        for (int i = 0; i < n; i++)
            j[i] = core[i] ? add(add(b[i], shift), mul(y[i], a1)) : b[i];
        if (!second)
            return;
        double a2 = 0;
        for (int i = 0; i < n; i++) {
            a2 += .5 * w[i] * hess(i, j[i]);
            if (core[i])
                a2 += a1 * w[i] * dot(grad[i], sub(b[i], bar));
        }
        a2 = -a2 / den;
        for (int i = 0; i < n; i++)
            q[i] = core[i] ? add(mul(sub(b[i], bar), a1), mul(y[i], a2)) : V{};
    }
    double d1(const std::vector<V> &b) const {
        double z = 0;
        for (int i = 0; i < n; i++)
            z += 2 * w[i] * (X * (u[i][0] - mu) - C * xc[i]) * b[i][0];
        return z;
    }
    double s1(const std::vector<V> &b) const {
        double z = 0;
        for (int i = 0; i < n; i++)
            z += 2 * w[i] * (u[i][0] - mu) * b[i][0];
        return z;
    }
    double k1(const std::vector<V> &b) const {
        double z = 0;
        for (int i = 0; i < n; i++)
            z += w[i] * dot(grad[i], b[i]);
        return z;
    }
    double m1(const std::vector<V> &b) const {
        double z = 0;
        for (int i = 0; i < n; i++)
            z += 2 * w[i] * u[i][0] * b[i][0];
        return z;
    }
    std::array<double, 5> second(const std::vector<V> &j, const std::vector<V> &q) const {
        double sx = 0, pm = 0, cs = 0, cq = 0, k = 0, m = 0;
        for (int i = 0; i < n; i++) {
            sx += w[i] * (j[i][0] * j[i][0] + 2 * (u[i][0] - mu) * q[i][0]);
            pm += w[i] * j[i][0];
            cs += w[i] * xc[i] * j[i][0];
            cq += w[i] * xc[i] * q[i][0];
            k += w[i] * (dot(grad[i], q[i]) + .5 * hess(i, j[i]));
            m += w[i] * (j[i][0] * j[i][0] + 2 * u[i][0] * q[i][0]);
        }
        sx -= pm * pm;
        return {X * sx - cs * cs - 2 * C * cq, sx, k, m, d1(j) * d1(j)};
    }
};
// O(1) sparse-direction contractions; verified against the O(N) implementation.
// Contractions shared by the two tangent directions of every pair.
struct FastCache {
    const Cell &z;
    V Gc{}, Hcy{}, Y{};
    double Hc[3][3]{}, Hcyy = 0, Y2 = 0, Xc = 0, XY = 0;
    std::vector<V> Goff, Gprojected;
    V eCore{}, fCore{}, By{};
    double ey = 0, fy = 0, Byy = 0, Bsum[3][3]{};
    V B(int i, V v) const {
        auto g = z.energyGrad[i];
        return add(mul(g, dot(g, v)), mul(Happly(i, v), z.energy[i] - z.meanEnergy));
    }
    struct EnergyRates {
        double raw, rawV, local, corrected, correctedV;
    };
    EnergyRates energy(int i, int j, V bi, V bj, V shift, V bar, double a1, double a2) const {
        double m = 0, lin = 0, local = 0, crossTerm = 0, second = 0;
        for (int k : {i, j}) {
            V b = k == i ? bi : bj, g = z.energyGrad[k], v = B(k, b);
            double d = z.w[k] * dot(g, b);
            m += d;
            lin += 2 * (z.energy[k] - z.meanEnergy) * d;
            local += z.w[k] * dot(b, v);
            if (z.core[k]) {
                crossTerm += 2 * z.w[k] * dot(v, add(shift, mul(z.y[k], a1)));
                second += 2 * a1 * (z.energy[k] - z.meanEnergy) * d;
            }
        }
        V Bs{};
        for (int p = 0; p < 3; p++)
            for (int q = 0; q < 3; q++)
                Bs[p] += Bsum[p][q] * shift[q];
        double h = dot(shift, Bs) + 2 * a1 * dot(shift, By) + a1 * a1 * Byy;
        double newM = m + dot(eCore, shift) + a1 * ey;
        double newLin = lin + dot(fCore, shift) + a1 * fy;
        double Q = second - a1 * dot(fCore, bar) + a2 * fy;
        return {local - m * m, lin * lin, local, local + crossTerm + h + Q - newM * newM,
                newLin * newLin};
    }
    V Happly(int i, V a) const {
        return sub(mul(a, 1 / z.gam[i]), mul(z.u[i], dot(z.u[i], a) / std::pow(z.gam[i], 3)));
    }
    FastCache(const Cell &zz) : z(zz), Goff(z.n), Gprojected(z.n) {
        double sumG = 0, lambda = 0;
        for (int i = 0; i < z.n; i++) {
            Goff[i] = {z.w[i] * (z.X * (z.u[i][0] - z.mu) - z.C * z.xc[i]) / z.D, 0, 0};
            if (z.core[i]) {
                V vg = mul(z.energyGrad[i], z.w[i]), vf = mul(vg, 2 * (z.energy[i] - z.meanEnergy));
                eCore = add(eCore, vg);
                fCore = add(fCore, vf);
                ey += dot(vg, z.y[i]);
                fy += dot(vf, z.y[i]);
                V v = mul(B(i, z.y[i]), z.w[i]);
                By = add(By, v);
                Byy += dot(v, z.y[i]);
                for (int q = 0; q < 3; q++) {
                    V unit{};
                    unit[q] = 1;
                    V col = B(i, unit);
                    for (int p = 0; p < 3; p++)
                        Bsum[p][q] += z.w[i] * col[p];
                }
                Gc = add(Gc, mul(z.grad[i], z.w[i]));
                Y = add(Y, mul(z.y[i], z.w[i]));
                Hcy = add(Hcy, mul(Happly(i, z.y[i]), z.w[i]));
                Hcyy += z.w[i] * z.hess(i, z.y[i]);
                for (int a = 0; a < 3; a++)
                    for (int b = 0; b < 3; b++)
                        Hc[a][b] += z.w[i] * ((a == b ? 1 / z.gam[i] : 0) -
                                              z.u[i][a] * z.u[i][b] / std::pow(z.gam[i], 3));
                Y2 += z.w[i] * z.y[i][0] * z.y[i][0];
                Xc += z.w[i] * z.xc[i];
                XY += z.w[i] * z.xc[i] * z.y[i][0];
                sumG += Goff[i][0];
                lambda += Goff[i][0] * z.y[i][0];
            }
        }
        for (int i = 0; i < z.n; i++)
            Gprojected[i] = sub(sub(Goff[i], V{z.w[i] * sumG / z.mass, 0, 0}),
                                mul(sub(z.grad[i], mul(Gc, 1 / z.mass)), z.w[i] * lambda / z.den));
    }
    V Hsum(V a) const {
        V out{};
        for (int k = 0; k < 3; k++)
            for (int l = 0; l < 3; l++)
                out[k] += Hc[k][l] * a[l];
        return out;
    }
    std::array<double, 5> raw(int i, int j, V bi, V bj) const {
        V P = add(mul(bi, z.w[i]), mul(bj, z.w[j]));
        double B2 = z.w[i] * bi[0] * bi[0] + z.w[j] * bj[0] * bj[0];
        double CB = z.w[i] * z.xc[i] * bi[0] + z.w[j] * z.xc[j] * bj[0];
        double d1 = 2 * z.D * (dot(Goff[i], bi) + dot(Goff[j], bj));
        double S = B2 - P[0] * P[0];
        return {z.X * S - CB * CB, S, .5 * (z.w[i] * z.hess(i, bi) + z.w[j] * z.hess(j, bj)), B2,
                d1 * d1};
    }
    std::array<double, 5> projected(int i, int j, V bi, V bj, double &pmom, EnergyRates &en) const {
        V P = add(mul(bi, z.w[i]), mul(bj, z.w[j])), Pc{};
        double Ec = 0, YB = 0, CBc = 0;
        for (int k : {i, j}) {
            V b = k == i ? bi : bj;
            if (z.core[k]) {
                Pc = add(Pc, mul(b, z.w[k]));
                Ec += z.w[k] * dot(z.grad[k], b);
                YB += z.w[k] * z.y[k][0] * b[0];
                CBc += z.w[k] * z.xc[k] * b[0];
            }
        }
        V shift = mul(P, -1 / z.mass), bar = mul(Pc, 1 / z.mass);
        double Eg = z.w[i] * dot(z.grad[i], bi) + z.w[j] * dot(z.grad[j], bj);
        double a1 = -(Eg + dot(shift, Gc)) / z.den;
        double JH = z.w[i] * z.hess(i, bi) + z.w[j] * z.hess(j, bj);
        for (int k : {i, j}) {
            V b = k == i ? bi : bj;
            if (z.core[k])
                JH += 2 * z.w[k] * dot(b, Happly(k, add(shift, mul(z.y[k], a1))));
        }
        JH += dot(shift, Hsum(shift)) + 2 * a1 * dot(shift, Hcy) + a1 * a1 * Hcyy;
        double a2 = -(a1 * (Ec - dot(bar, Gc)) + .5 * JH) / z.den;
        en = energy(i, j, bi, bj, shift, bar, a1, a2);
        double B2 = z.w[i] * bi[0] * bi[0] + z.w[j] * bj[0] * bj[0];
        double M2 = B2 + 2 * shift[0] * Pc[0] + z.mass * shift[0] * shift[0] + 4 * a1 * YB +
                    (a1 * a1 + 2 * a2) * Y2;
        double CB = z.w[i] * z.xc[i] * bi[0] + z.w[j] * z.xc[j] * bj[0];
        double C1 = CB + shift[0] * Xc + a1 * XY, C2 = a1 * (CBc - bar[0] * Xc) + a2 * XY;
        double d1 = 2 * z.D * (dot(Gprojected[i], bi) + dot(Gprojected[j], bj));
        V check = add(add(P, mul(shift, z.mass)), mul(Y, a1));
        pmom = norm(check);
        return {z.X * M2 - C1 * C1 - 2 * z.C * C2, M2,
                a1 * (Ec - dot(bar, Gc)) + a2 * z.den + .5 * JH, M2, d1 * d1};
    }
};
struct Rate {
    double D = 0, S = 0, K = 0, M = 0, GD = 0;
};
int main(int argc, char **argv) {
    try {
        if (argc < 3)
            throw std::runtime_error("usage input output [max_cells] [basis_angle]");
        std::ifstream in(argv[1]);
        if (!in)
            throw std::runtime_error("input unavailable");
        int cells = 0, n = 0;
        double c = 0, e = 0, m = 0, eps = 0, nphys = 0, logL = 0;
        in >> cells >> n >> c >> e >> m >> eps >> nphys >> logL;
        if (!in || cells < 1 || n < 2 || c <= 0 || e <= 0 || m <= 0 || eps <= 0 || nphys <= 0 ||
            logL <= 0)
            throw std::runtime_error("Invalid ensemble header");
        int count = argc > 3 ? std::min(cells, std::stoi(argv[3])) : cells;
        double angle = argc > 4 ? std::stod(argv[4]) : 0.;
        std::ofstream out(argv[2]);
        if (!out)
            throw std::runtime_error("output unavailable");
        out << std::setprecision(17);
        out << "cell,mass_core,energy_radial_derivative,eps02_m2,off_LD,protected_LD,off_LS,"
               "protected_LS,off_LM,protected_LM,off_LK,protected_LK,off_GD,protected_GD,off_Lg,"
               "protected_Lg,infinite_clone_Lg,clone8192_Lg,clone32768_Lg,clone131072_Lg,clone_"
               "Dnoise_per_inverseN,clone_GD_per_inverseN,maximum_projected_noise_momentum,maximum_"
               "projected_noise_energy_second,cap_pair_fraction,minimum_threshold_gap_eV,off_first_"
               "g,protected_first_g,off_linear_abs_rate,protected_linear_abs_rate,maximum_pair_s_"
               "rate,off_first_M,protected_first_M,off_first_S,protected_first_S,energy_variance_"
               "dimensionless,off_energy_LS,protected_energy_LS,off_energy_GS,protected_energy_GS,"
               "off_energy_Lg,protected_energy_Lg,infinite_clone_energy_Lg\n";
        double rest = m * c * c / e, rmin = 1 / std::cbrt(4 * std::acos(-1.) / 3 * nphys),
               sigmaMax = 1 / (nphys * rmin);
        double maxK = 0, maxMoment = 0;
        for (int cell = 0; cell < count; cell++) {
            Cell z(n);
            for (int i = 0; i < n; i++)
                in >> z.w[i] >> z.x[i] >> z.u[i][0] >> z.u[i][1] >> z.u[i][2];
            if (!in)
                throw std::runtime_error("incomplete input");
            z.init(rest);
            z.initEnergy(rest);
            if (!(z.Senergy > 0))
                throw std::runtime_error("Zero energy variance");
            std::vector<V> A(n), b(n), jv(n), qv(n), zero(n), JA(n);
            double cloneBC = 0, cloneGD = 0, capPairs = 0, totalPairs = 0, noisePmax = 0,
                   noiseKmax = 0, gap = 1e99;
            for (int i = 0; i < n; i++) {
                double energy = dot(z.u[i], z.u[i]) / (z.gam[i] + 1) * rest;
                gap = std::min(gap, std::abs(energy - 20));
            }
            double rawELS = 0, protELS = 0, rawEGS = 0, protEGS = 0, infiniteELS = 0;
            FastCache fast(z);
            Rate raw, prot;
            double absOff = 0, absProt = 0, maxSrate = 0;
            for (int i = 0; i < n; i++)
                for (int j = i + 1; j < n; j++) {
                    // Replicas at exactly equal velocities have zero pair response.
                    if (z.u[i] == z.u[j])
                        continue;
                    V beta = mul(add(z.u[i], z.u[j]), 1 / (z.gam[i] + z.gam[j]));
                    double gc = 1 / std::sqrt(1 - dot(beta, beta));
                    V us = add(z.u[i],
                               mul(beta, gc * gc / (gc + 1) * dot(beta, z.u[i]) - gc * z.gam[i]));
                    double pstar = norm(us);
                    if (pstar == 0)
                        continue;
                    double gs = std::sqrt(1 + pstar * pstar), rel = 2 * c * pstar / gs,
                           relInvariant = rel / (1 + pstar * pstar / (gs * gs));
                    double b0 = e * e /
                                (2 * std::acos(-1.) * eps * (m * gs / 2) * rel * relInvariant),
                           sigma = std::acos(-1.) * b0 * b0 * logL;
                    totalPairs++;
                    if (sigma > sigmaMax)
                        capPairs++;
                    sigma = std::min(sigma, sigmaMax);
                    double kappa = nphys * sigma * rel * gs * gs / (z.gam[i] * z.gam[j]);
                    auto boost = [&](V a) {
                        return add(a, mul(beta, gc * gc / (gc + 1) * dot(beta, a)));
                    };
                    V Lp = boost(us);
                    maxSrate = std::max(maxSrate, kappa * (n - 1) * std::max(z.w[i], z.w[j]));
                    absOff += kappa * (z.w[j] * std::abs(dot(fast.Goff[i], Lp)) +
                                       z.w[i] * std::abs(dot(fast.Goff[j], Lp)));
                    absProt += kappa * (z.w[j] * std::abs(dot(fast.Gprojected[i], Lp)) +
                                        z.w[i] * std::abs(dot(fast.Gprojected[j], Lp)));
                    A[i] = sub(A[i], mul(Lp, z.w[j] * kappa));
                    A[j] = add(A[j], mul(Lp, z.w[i] * kappa));
                    V axis = mul(us, 1 / pstar), pick{};
                    int kmin = 0;
                    for (int k = 1; k < 3; k++)
                        if (std::abs(axis[k]) < std::abs(axis[kmin]))
                            kmin = k;
                    pick[kmin] = 1;
                    V e1 = cross(axis, pick);
                    e1 = mul(e1, 1 / norm(e1));
                    V e2 = cross(axis, e1);
                    V f1 = add(mul(e1, std::cos(angle)), mul(e2, std::sin(angle))),
                      f2 = add(mul(e1, -std::sin(angle)), mul(e2, std::cos(angle)));
                    for (V tangent : {f1, f2}) {
                        V t = mul(boost(tangent), pstar);
                        double dx = z.xc[i] - z.xc[j];
                        cloneBC += z.w[i] * z.w[j] * kappa * dx * dx * t[0] * t[0];
                        double h = 2 * (z.X * (z.u[i][0] - z.u[j][0]) - z.C * dx);
                        cloneGD += z.w[i] * z.w[j] * kappa * h * h * t[0] * t[0];
                        double wmax = std::max(z.w[i], z.w[j]), p = std::min(z.w[i], z.w[j]) / wmax;
                        for (int outcome = 0; outcome < 2; outcome++) {
                            double prob = outcome == 0 ? p : 1 - p;
                            if (prob <= 0)
                                continue;
                            b[i] = {};
                            b[j] = {};
                            V amp = mul(t, std::sqrt(wmax * kappa * prob));
                            if (outcome == 0) {
                                b[i] = amp;
                                b[j] = mul(amp, -1);
                            } else if (z.w[i] < z.w[j])
                                b[i] = amp;
                            else
                                b[j] = mul(amp, -1);
                            auto r = fast.raw(i, j, b[i], b[j]);
                            raw.D += r[0];
                            raw.S += r[1];
                            raw.K += r[2];
                            raw.M += r[3];
                            raw.GD += r[4];
                            double pmom = 0;
                            FastCache::EnergyRates en{};
                            auto pr = fast.projected(i, j, b[i], b[j], pmom, en);
                            rawELS += en.raw;
                            rawEGS += en.rawV;
                            infiniteELS += en.local;
                            protELS += en.corrected;
                            protEGS += en.correctedV;
                            prot.D += pr[0];
                            prot.S += pr[1];
                            prot.K += pr[2];
                            prot.M += pr[3];
                            prot.GD += pr[4];
                            noisePmax = std::max(noisePmax, pmom);
                            noiseKmax = std::max(noiseKmax, std::abs(pr[2]));
                        }
                    }
                }
            // Add the deterministic drift to the quadratic noise contributions.
            raw.D += z.d1(A);
            raw.S += z.s1(A);
            raw.K += z.k1(A);
            raw.M += z.m1(A);
            z.project(A, JA, qv, false);
            prot.D += z.d1(JA);
            prot.S += z.s1(JA);
            prot.K += z.k1(JA);
            prot.M += z.m1(JA);
            rawELS += z.energyFirst(A);
            infiniteELS += z.energyFirst(A);
            protELS += z.energyFirst(JA);
            auto energyLg = [&](double LS, double GS) {
                return LS / (2 * z.Senergy) - GS / (8 * z.Senergy * z.Senergy);
            };
            double Cdot = 0;
            for (int i = 0; i < n; i++)
                Cdot += z.w[i] * z.xc[i] * A[i][0];
            double Ddet = z.X * raw.M - 2 * z.C * Cdot;
            auto lg = [&](double D, double GD) { return D / (2 * z.D) - GD / (8 * z.D * z.D); };
            double g0 = Ddet / (2 * z.D), g1 = lg(Ddet - cloneBC / 8192, cloneGD / 8192),
                   g4 = lg(Ddet - cloneBC / 32768, cloneGD / 32768),
                   g16 = lg(Ddet - cloneBC / 131072, cloneGD / 131072);
            out << cell << ',' << z.mass << ',' << z.den << ',' << z.D << ',' << raw.D << ','
                << prot.D << ',' << raw.S << ',' << prot.S << ',' << raw.M << ',' << prot.M << ','
                << raw.K << ',' << prot.K << ',' << raw.GD << ',' << prot.GD << ','
                << lg(raw.D, raw.GD) << ',' << lg(prot.D, prot.GD) << ',' << g0 << ',' << g1 << ','
                << g4 << ',' << g16 << ',' << cloneBC << ',' << cloneGD << ',' << noisePmax << ','
                << noiseKmax << ',' << capPairs / totalPairs << ',' << gap << ','
                << z.d1(A) / (2 * z.D) << ',' << z.d1(JA) / (2 * z.D) << ',' << absOff << ','
                << absProt << ',' << maxSrate << ',' << z.m1(A) << ',' << z.m1(JA) << ',' << z.s1(A)
                << ',' << z.s1(JA) << ',' << z.Senergy << ',' << rawELS << ',' << protELS << ','
                << rawEGS << ',' << protEGS << ',' << energyLg(rawELS, rawEGS) << ','
                << energyLg(protELS, protEGS) << ',' << energyLg(infiniteELS, 0) << '\n';
            maxK = std::max(maxK, std::abs(prot.K));
            maxMoment = std::max(maxMoment, noisePmax);
            if ((cell + 1) % 128 == 0)
                std::cout << "GENERATOR_PROGRESS " << cell + 1 << "/" << count << std::endl;
        }
        std::cout << "GENERATOR_COMPLETE cells=" << count << " maximum_projected_LK=" << maxK
                  << " max_noise_P=" << maxMoment << std::endl;
    } catch (const std::exception &ex) {
        std::cerr << ex.what() << std::endl;
        return 1;
    }
    return 0;
}
