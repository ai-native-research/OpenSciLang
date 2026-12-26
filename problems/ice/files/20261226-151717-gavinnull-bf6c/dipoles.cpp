// Molecular dipoles of an MB-pol water cluster with MBX: for each molecule the permanent and induced dipole
// (in the internal units of MBX; scale with an isolated monomer), and the induced dipole projected on the
// permanent one. Usage: dipoles FILE.xyz SETTINGS.json
#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
#include "bblock/system.h"

int main(int argc, char **argv) {
    std::ifstream in(argv[1]), js(argv[2]);
    std::stringstream b; b << js.rdbuf();
    int nat; std::string line;
    in >> nat; std::getline(in, line); std::getline(in, line);
    bblock::System s;
    for (int i = 0; i < nat / 3; i++) {
        std::vector<double> xyz;
        for (int k = 0; k < 3; k++) { std::string el; double x, y, z; in >> el >> x >> y >> z; xyz.insert(xyz.end(), {x, y, z}); }
        s.AddMonomer(xyz, {"O", "H", "H"}, "h2o");
    }
    s.SetUpFromJson(b.str());
    s.Energy(false);
    std::vector<double> mp, mi;
    s.GetMolecularDipoles(mp, mi);
    std::cout.precision(8);
    std::cout << "# molecule |mu_perm| |mu_ind| mu_ind.unit(mu_perm)\n";
    for (int i = 0; i < nat / 3; i++) {
        double p = 0, q = 0, pq = 0;
        for (int k = 0; k < 3; k++) { p += mp[3 * i + k] * mp[3 * i + k]; q += mi[3 * i + k] * mi[3 * i + k]; pq += mp[3 * i + k] * mi[3 * i + k]; }
        std::cout << i << " " << std::sqrt(p) << " " << std::sqrt(q) << " " << pq / std::sqrt(p) << "\n";
    }
    return 0;
}
