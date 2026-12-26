// Many-body decomposition of the MB-pol energy of one water cluster with MBX.
// Usage: decomp FILE.xyz SETTINGS.json [cut3]
// Prints, in kJ/mol: the total energy and MBX's own terms (1b, 2b poly, 3b poly, dispersion, permanent and
// induced electrostatics), the induction energy summed over all dimers, the three-body induction summed over
// all trimers whose three O-O distances are below cut3 (default 7 angstrom), and two checks of additivity.
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
#include "bblock/system.h"

static const double KCAL = 4.184;
static std::string settings;

struct Mol { std::vector<double> xyz; };

static void add(bblock::System &s, const Mol &m) {
    s.AddMonomer(m.xyz, {"O", "H", "H"}, "h2o");
}

struct Parts { double tot, perm, ind; };

static Parts sub(const std::vector<const Mol *> &ms) {
    bblock::System s;
    for (auto m : ms) add(s, *m);
    s.SetUpFromJson(settings);
    Parts p;
    p.tot = s.Energy(false) * KCAL;
    s.Electrostatics(false);
    p.perm = s.GetPermanentElectrostaticEnergy() * KCAL;
    p.ind = s.GetInducedElectrostaticEnergy() * KCAL;
    return p;
}

int main(int argc, char **argv) {
    if (argc < 3) { std::cerr << "usage: decomp FILE.xyz SETTINGS.json [cut3]\n"; return 1; }
    double cut3 = argc > 3 ? atof(argv[3]) : 7.0;
    std::ifstream in(argv[1]);
    std::ifstream js(argv[2]);
    std::stringstream b; b << js.rdbuf(); settings = b.str();
    int nat; std::string line;
    in >> nat; std::getline(in, line); std::getline(in, line);
    std::vector<Mol> mols(nat / 3);
    for (int i = 0; i < nat; i++) {
        std::string el; double x, y, z; in >> el >> x >> y >> z;
        mols[i / 3].xyz.insert(mols[i / 3].xyz.end(), {x, y, z});
    }
    size_t n = mols.size();
    std::cout << std::setprecision(10);

    // whole cluster and MBX's own terms
    bblock::System s;
    for (auto &m : mols) add(s, m);
    s.SetUpFromJson(settings);
    double etot = s.Energy(false) * KCAL;
    double e1 = s.OneBodyEnergy(false) * KCAL, e2p = s.TwoBodyEnergy(false) * KCAL, e3p = s.ThreeBodyEnergy(false) * KCAL;
    double e4p = s.FourBodyEnergy(false) * KCAL, edisp = s.Dispersion(false) * KCAL;
    double eelec = s.Electrostatics(false) * KCAL;
    double eperm = s.GetPermanentElectrostaticEnergy() * KCAL, eind = s.GetInducedElectrostaticEnergy() * KCAL;
    std::cout << "n " << n << "\ntotal " << etot << "\none_body " << e1 << "\ntwo_body_poly " << e2p << "\nthree_body_poly " << e3p
              << "\nfour_body_poly " << e4p << "\ndispersion " << edisp << "\nelectrostatics " << eelec << "\npermanent " << eperm
              << "\ninduction " << eind << "\nsum_minus_total " << e1 + e2p + e3p + e4p + edisp + eelec - etot << "\n";

    // monomers
    std::vector<double> mono(n);
    double sum1 = 0;
    for (size_t i = 0; i < n; i++) { mono[i] = sub({&mols[i]}).tot; sum1 += mono[i]; }

    // dimers
    std::vector<double> ind2(n * n, 0.0);
    double sum2 = 0, sumperm2 = 0, sumind2 = 0;
    for (size_t i = 0; i < n; i++)
        for (size_t j = i + 1; j < n; j++) {
            Parts p = sub({&mols[i], &mols[j]});
            sum2 += p.tot - mono[i] - mono[j];
            sumperm2 += p.perm;
            sumind2 += p.ind;
            ind2[i * n + j] = ind2[j * n + i] = p.ind;
        }
    std::cout << "monomers_sum " << sum1 << "\ntwo_body_total " << sum2 << "\npermanent_from_dimers " << sumperm2
              << "\ninduction_two_body " << sumind2 << "\n";

    // trimers with all O-O distances below cut3: three-body induction
    auto dist = [&](size_t i, size_t j) {
        double d = 0;
        for (int k = 0; k < 3; k++) d += std::pow(mols[i].xyz[k] - mols[j].xyz[k], 2);
        return std::sqrt(d);
    };
    double sumind3 = 0;
    long count = 0;
    for (size_t i = 0; i < n; i++)
        for (size_t j = i + 1; j < n; j++) {
            if (dist(i, j) >= cut3) continue;
            for (size_t k = j + 1; k < n; k++) {
                if (dist(i, k) >= cut3 || dist(j, k) >= cut3) continue;
                Parts p = sub({&mols[i], &mols[j], &mols[k]});
                sumind3 += p.ind - ind2[i * n + j] - ind2[i * n + k] - ind2[j * n + k];
                count++;
            }
        }
    std::cout << "trimers " << count << "\ninduction_three_body_cut " << sumind3 << "\n";
    return 0;
}
