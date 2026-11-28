// Fast 24-thread C++20 Orbit Builder & Orbit Column Matrix Builder (V2)
// Mode 1 (`--orbits <nG> <m> <perm_bin> <sgn_bin> <out_orb_parts_bin>`):
//   Builds exact (G x Z_AB) signed orbit partition for H_4 (14,400 x m) in <0.5s!
// Mode 2 (`--cols <orb_bin> <sigs_taus_bin> <cols_out_bin>`):
//   Builds (D x K) float64 orbit column matrix from K (sig, tau) pairs in <0.1s!
#include <iostream>
#include <fstream>
#include <vector>
#include <cstdint>
#include <cstring>
#include <algorithm>
#include <omp.h>

int run_cols(const char* orb_path, const char* st_path, const char* cols_out) {
    int dim = 0, m = 0, D = 0;
    double eta = 0.0;
    std::vector<int32_t> orbit_id, orbit_sizes;
    std::vector<int8_t> orbit_eps;
    {
        std::ifstream fin(orb_path, std::ios::binary);
        if (!fin) return 2;
        fin.read(reinterpret_cast<char*>(&dim), sizeof(int32_t));
        fin.read(reinterpret_cast<char*>(&m), sizeof(int32_t));
        fin.read(reinterpret_cast<char*>(&D), sizeof(int32_t));
        fin.read(reinterpret_cast<char*>(&eta), sizeof(double));
        orbit_id.resize(size_t(m) * m);
        orbit_eps.resize(size_t(m) * m);
        orbit_sizes.resize(D);
        fin.read(reinterpret_cast<char*>(orbit_id.data()), sizeof(int32_t) * m * m);
        fin.read(reinterpret_cast<char*>(orbit_eps.data()), sizeof(int8_t) * m * m);
        fin.read(reinterpret_cast<char*>(orbit_sizes.data()), sizeof(int32_t) * D);
    }

    int m_c = 0, K = 0;
    std::vector<int8_t> all_sigs, all_taus;
    {
        std::ifstream fin(st_path, std::ios::binary);
        if (!fin) return 3;
        fin.read(reinterpret_cast<char*>(&m_c), sizeof(int32_t));
        fin.read(reinterpret_cast<char*>(&K), sizeof(int32_t));
        all_sigs.resize(size_t(K) * m);
        all_taus.resize(size_t(K) * m);
        fin.read(reinterpret_cast<char*>(all_sigs.data()), size_t(K) * m);
        fin.read(reinterpret_cast<char*>(all_taus.data()), size_t(K) * m);
    }

    std::vector<double> inv_sz(D);
    for (int o = 0; o < D; ++o) inv_sz[o] = 1.0 / double(orbit_sizes[o]);

    // Output (K x D) row-major so each column k is contiguous (easy to stack in Python!)
    std::vector<double> A_KD(size_t(K) * D, 0.0);
    #pragma omp parallel for schedule(static)
    for (int k = 0; k < K; ++k) {
        std::vector<int32_t> acc(D, 0);
        const int8_t* s = &all_sigs[size_t(k) * m];
        const int8_t* t = &all_taus[size_t(k) * m];
        for (int i = 0; i < m; ++i) {
            int si = s[i];
            const int32_t* orow = &orbit_id[size_t(i) * m];
            const int8_t* erow = &orbit_eps[size_t(i) * m];
            for (int j = 0; j < m; ++j) {
                int o = orow[j];
                if (o >= 0) acc[o] += int32_t(erow[j]) * si * int32_t(t[j]);
            }
        }
        double* out_row = &A_KD[size_t(k) * D];
        for (int o = 0; o < D; ++o) out_row[o] = double(acc[o]) * inv_sz[o];
    }

    std::ofstream fout(cols_out, std::ios::binary);
    fout.write(reinterpret_cast<const char*>(&K), sizeof(int32_t));
    fout.write(reinterpret_cast<const char*>(&D), sizeof(int32_t));
    fout.write(reinterpret_cast<const char*>(A_KD.data()), sizeof(double) * A_KD.size());
    return 0;
}

int run_orbits(int nG, int m, const char* perm_path, const char* sgn_path, const char* out_path) {
    std::vector<int32_t> perm(size_t(nG) * m);
    std::vector<int8_t> sgn(size_t(nG) * m);
    {
        std::ifstream fp(perm_path, std::ios::binary);
        std::ifstream fs(sgn_path, std::ios::binary);
        if (!fp || !fs) return 2;
        fp.read(reinterpret_cast<char*>(perm.data()), sizeof(int32_t) * nG * m);
        fs.read(reinterpret_cast<char*>(sgn.data()), sizeof(int8_t) * nG * m);
    }

    // Transpose perm/sgn to (m x nG) for cache-local column access!
    std::vector<int32_t> permT(size_t(m) * nG);
    std::vector<int8_t> sgnT(size_t(m) * nG);
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < m; ++i) {
        for (int g = 0; g < nG; ++g) {
            permT[size_t(i) * nG + g] = perm[size_t(g) * m + i];
            sgnT[size_t(i) * nG + g] = sgn[size_t(g) * m + i];
        }
    }

    std::vector<int32_t> orbit_id(size_t(m) * m, -2);
    std::vector<int8_t> orbit_eps(size_t(m) * m, 0);
    std::vector<int32_t> orbit_sizes, rep_i, rep_j;
    std::vector<std::pair<int64_t, int8_t>> buf(2 * size_t(nG));

    int32_t oid = 0;
    for (int i = 0; i < m; ++i) {
        const int32_t* pi = &permT[size_t(i) * nG];
        const int8_t* si = &sgnT[size_t(i) * nG];
        for (int j = 0; j < m; ++j) {
            if (orbit_id[size_t(i) * m + j] != -2) continue;
            const int32_t* pj = &permT[size_t(j) * nG];
            const int8_t* sj = &sgnT[size_t(j) * nG];
            for (int g = 0; g < nG; ++g) {
                int64_t a = pi[g], b = pj[g];
                int8_t s = int8_t(si[g] * sj[g]);
                buf[2 * g] = {a * m + b, s};
                buf[2 * g + 1] = {b * m + a, s};
            }
            std::sort(buf.begin(), buf.end(), [](const auto& x, const auto& y) { return x.first < y.first; });
            bool annihilated = false;
            int64_t target_key = int64_t(i) * m + j;
            int8_t ref_s = 1;
            int32_t sz = 0;
            size_t idx = 0;
            while (idx < buf.size()) {
                int64_t key = buf[idx].first;
                int8_t s0 = buf[idx].second;
                size_t nxt = idx + 1;
                while (nxt < buf.size() && buf[nxt].first == key) {
                    if (buf[nxt].second != s0) annihilated = true;
                    ++nxt;
                }
                if (key == target_key) ref_s = s0;
                ++sz;
                idx = nxt;
            }
            idx = 0;
            if (annihilated) {
                while (idx < buf.size()) {
                    int64_t key = buf[idx].first;
                    orbit_id[size_t(key)] = -1;
                    orbit_eps[size_t(key)] = 0;
                    size_t nxt = idx + 1;
                    while (nxt < buf.size() && buf[nxt].first == key) ++nxt;
                    idx = nxt;
                }
            } else {
                while (idx < buf.size()) {
                    int64_t key = buf[idx].first;
                    int8_t s0 = int8_t(buf[idx].second * ref_s);
                    orbit_id[size_t(key)] = oid;
                    orbit_eps[size_t(key)] = s0;
                    size_t nxt = idx + 1;
                    while (nxt < buf.size() && buf[nxt].first == key) ++nxt;
                    idx = nxt;
                }
                orbit_sizes.push_back(sz);
                rep_i.push_back(i);
                rep_j.push_back(j);
                ++oid;
            }
        }
    }

    std::ofstream fout(out_path, std::ios::binary);
    fout.write(reinterpret_cast<const char*>(&oid), sizeof(int32_t));
    fout.write(reinterpret_cast<const char*>(orbit_id.data()), sizeof(int32_t) * m * m);
    fout.write(reinterpret_cast<const char*>(orbit_eps.data()), sizeof(int8_t) * m * m);
    fout.write(reinterpret_cast<const char*>(orbit_sizes.data()), sizeof(int32_t) * oid);
    fout.write(reinterpret_cast<const char*>(rep_i.data()), sizeof(int32_t) * oid);
    fout.write(reinterpret_cast<const char*>(rep_j.data()), sizeof(int32_t) * oid);
    return 0;
}

int main(int argc, char** argv) {
    if (argc >= 2 && std::strcmp(argv[1], "--cols") == 0 && argc >= 5) {
        return run_cols(argv[2], argv[3], argv[4]);
    }
    if (argc >= 2 && std::strcmp(argv[1], "--orbits") == 0 && argc >= 7) {
        return run_orbits(std::atoi(argv[2]), std::atoi(argv[3]), argv[4], argv[5], argv[6]);
    }
    std::cerr << "Usage: orb_tools_v2 --cols ... | --orbits ...\n";
    return 1;
}
