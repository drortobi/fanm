// fanm - fast Anisotropic Network Model: computes only the slowest modes
// with the Spectra iterative eigensolver (built on Eigen).

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <string>
#include <string_view>
#include <vector>

#include "Eigen/Core"
#include "Spectra/SymEigsSolver.h"  // also includes MatOp/DenseSymMatProd.h

using namespace std;
using namespace Spectra;

struct Node {
    string name;   // "RES C NNNNI": residue name, chain, number, insertion code (PDB columns 18-27)
    string res;    // residue name
    string chain;  // chain identifier
    int num = 0;   // residue number
    bool protein = false;  // C-alpha of an amino acid (standard or modified), not a hetero-atom node
    double x = 0.0;
    double y = 0.0;
    double z = 0.0;
};

struct HetAtm {
    string atom; // atom name
    string mono; // monomer (residue) name
};

enum class StructFormat { PDB, MMCIF };

StructFormat detect_format(const string& path, size_t& ext_pos);
vector<Node> get_nodes(const string& path, StructFormat fmt, const vector<HetAtm>& hetero, bool use_hetero, bool all_models);
vector<Node> get_nodes_pdb(const string& pdb, const vector<HetAtm>& hetero, bool use_hetero, bool all_models);
vector<Node> get_nodes_cif(const string& cif, const vector<HetAtm>& hetero, bool use_hetero, bool all_models);
void report_models(const string& path, int models, bool all_models);
vector<HetAtm> read_hetero(const string& hetero_file_name);
bool is_selected_hetero(const vector<HetAtm>& hetero, string_view atom_field, string_view mono_field);
vector<string> parse_chains(const string& arg);
int deflate_rigid_body_modes(Eigen::MatrixXd& H, const vector<Node>& nodes, const vector<int>& component,
                             int parts, double sigma, vector<int>& part_size);
bool solve_slowest(const Eigen::MatrixXd& H, int nev, Eigen::VectorXd& evalues, Eigen::MatrixXd& evec);
vector<vector<double>> calcCV(int amino_num, const Eigen::MatrixXd& evec, const Eigen::VectorXd& evalues, int first_mode);

static inline string_view trim(string_view s) {
    const size_t first = s.find_first_not_of(" \t");
    if (first == string_view::npos) return string_view();
    const size_t last = s.find_last_not_of(" \t");
    return s.substr(first, last - first + 1);
}

static inline double parse_coord(const string& line, size_t offset, size_t len) {
    return std::strtod(line.substr(offset, len).c_str(), nullptr);
}

int main(int argc, char** argv) {
    ios::sync_with_stdio(false);

    if (argc < 3) {
        cerr << "Usage: " << argv[0] << " Rcut <structure file> [-s n] [-a <hetatm>] [-c chains] [-h] [-n] [-r] [-m]\n"
             << " structure file: PDB (.pdb, .ent, .pdb1, ...) or PDBx/mmCIF (.cif, .mmcif)\n"
             << " -s n       compute and output the n slowest non-trivial modes (default 10)\n"
             << " -a <file>  hetero atoms\n"
             << " -c chains  output only ANM modes of the selected chains (e.g. AB, or A,B)\n"
             << " -h         output hessian matrix\n"
             << " -n         output nodes\n"
             << " -r         output covariance matrix\n"
             << " -m         use all models (default: first model only)\n";
        return 1;
    }

    char* end = nullptr;
    const double Rcut = std::strtod(argv[1], &end);
    if (end == argv[1] || *end != '\0' || !(Rcut > 0.0)) {
        cerr << "Rcut must be a positive number, got: " << argv[1] << '\n';
        return 1;
    }
    const double Rcut2 = Rcut * Rcut;
    const string pdb_file_name(argv[2]);

    // Base file name: no folder, no extension
    const size_t slash_pos = pdb_file_name.find_last_of("\\/");
    const size_t start_pos = (slash_pos == string::npos) ? 0 : slash_pos + 1;

    size_t ext_pos = string::npos;
    const StructFormat fmt = detect_format(pdb_file_name, ext_pos);
    if (ext_pos == string::npos || ext_pos < start_pos) {
        cerr << "unknown structure file type: " << pdb_file_name
             << " (expected .pdb, .ent, .pdbN, .cif or .mmcif)\n";
        return 1;
    }
    const string file_name = pdb_file_name.substr(start_pos, ext_pos - start_pos);

    // Command line flags
    string hetero_file_name;
    int slowmodes = 10;
    bool out_hessian = false;
    bool out_nodes = false;
    bool out_cv = false;
    bool het = false;
    bool select_chain = false;
    bool all_models = false;
    vector<string> chains;

    for (int k = 3; k < argc; ++k) {
        if (argv[k][0] != '-' || std::strlen(argv[k]) != 2) {
            cerr << "unknown flag " << argv[k] << '\n';
            return 1;
        }
        switch (argv[k][1]) {
            case 's':
                if (k + 1 < argc && std::isdigit(static_cast<unsigned char>(argv[k + 1][0]))) {
                    slowmodes = std::atoi(argv[++k]);
                } else {
                    cerr << "Missing number of slow modes to output\n";
                    return 1;
                }
                break;
            case 'c':
                if (k + 1 < argc && argv[k + 1][0] != '-') {
                    chains = parse_chains(argv[++k]);
                    select_chain = true;
                } else {
                    cerr << "Missing chain identifiers\n";
                    return 1;
                }
                break;
            case 'a':
                if (k + 1 < argc) {
                    hetero_file_name = argv[++k];
                    het = true;
                } else {
                    cerr << "Missing hetero atom file name\n";
                    return 1;
                }
                break;
            case 'h':
                out_hessian = true;
                break;
            case 'n':
                out_nodes = true;
                break;
            case 'r':
                out_cv = true;
                break;
            case 'm':
                all_models = true;
                break;
            default:
                cerr << "unknown flag -" << argv[k][1] << '\n';
                return 1;
        }
    }

    const vector<HetAtm> hetero = het ? read_hetero(hetero_file_name) : vector<HetAtm>{};
    const vector<Node> nodes = get_nodes(pdb_file_name, fmt, hetero, het, all_models);
    const int amino_num = static_cast<int>(nodes.size());

    if (amino_num == 0) {
        cerr << "No valid nodes found in " << pdb_file_name << '\n';
        return 1;
    }

    const int node_num = 3 * amino_num;

    // Chain selection mask: amino acids of the selected chains
    vector<char> is_selected_node;
    if (select_chain) {
        is_selected_node.resize(amino_num, 0);
        int selected = 0;
        for (int i = 0; i < amino_num; ++i) {
            if (nodes[i].protein && std::find(chains.begin(), chains.end(), nodes[i].chain) != chains.end()) {
                is_selected_node[i] = 1;
                ++selected;
            }
        }
        if (selected == 0) {
            cerr << "warning: no amino-acid nodes in the selected chains\n";
        }
    }

    if (out_nodes) {
        ofstream Findex(file_name + "_nodes.txt");
        Findex << fixed << setprecision(3);
        for (int i = 0; i < amino_num; ++i) {
            if (!select_chain || is_selected_node[i]) {
                Findex << nodes[i].name << ' '
                       << setw(8) << nodes[i].x
                       << setw(8) << nodes[i].y
                       << setw(8) << nodes[i].z
                       << '\n';
            }
        }
    }

    // Build the symmetric Hessian matrix, one pass over the upper triangle (j > i)
    Eigen::MatrixXd H = Eigen::MatrixXd::Zero(node_num, node_num);

    // Union-find over the springs, to find the disconnected parts of the network
    vector<int> springs(amino_num, 0);  // number of springs on each node
    vector<int> parent(amino_num);
    std::iota(parent.begin(), parent.end(), 0);
    auto find_root = [&parent](int a) {
        while (parent[a] != a) {
            parent[a] = parent[parent[a]];
            a = parent[a];
        }
        return a;
    };

    for (int i = 0; i < amino_num; ++i) {
        const int i3 = 3 * i;
        for (int j = i + 1; j < amino_num; ++j) {
            const double dx = nodes[i].x - nodes[j].x;
            const double dy = nodes[i].y - nodes[j].y;
            const double dz = nodes[i].z - nodes[j].z;
            const double Rij2 = dx * dx + dy * dy + dz * dz;

            if (Rij2 < Rcut2 && Rij2 > 0.0) {
                const int j3 = 3 * j;
                const double invR2 = 1.0 / Rij2;  // spring constant gamma = 1
                const double d[3] = {dx, dy, dz};
                parent[find_root(i)] = find_root(j);
                ++springs[i];
                ++springs[j];

                for (int a = 0; a < 3; ++a) {
                    for (int b = 0; b < 3; ++b) {
                        const double h = d[a] * d[b] * invR2;
                        H(i3 + a, i3 + b) += h;  // diagonal super-element (i, i)
                        H(j3 + a, j3 + b) += h;  // diagonal super-element (j, j)
                        H(i3 + a, j3 + b) = -h;  // off-diagonal super-element (i, j)
                        H(j3 + a, i3 + b) = -h;  // off-diagonal super-element (j, i)
                    }
                }
            }
        }
    }

    // Number the disconnected parts 0, 1, ... in order of their first node
    vector<int> component(amino_num, -1);
    int parts = 0;
    {
        vector<int> root_id(amino_num, -1);
        for (int i = 0; i < amino_num; ++i) {
            const int r = find_root(i);
            if (root_id[r] < 0) root_id[r] = parts++;
            component[i] = root_id[r];
        }
    }

    if (out_hessian) {
        ofstream Fhessian(file_name + "_hessian.txt");
        Fhessian << fixed << setprecision(5);
        for (int i = 0; i < node_num; ++i) {
            for (int j = 0; j < node_num; ++j)
                Fhessian << setw(11) << H(i, j);
            Fhessian << '\n';
        }
    }

    // Upper bound on the largest eigenvalue (Gershgorin: the largest absolute
    // row sum). Only the smallest eigenvalues are computed, so this sets the
    // scale for what counts as zero.
    double max_eig_bound = 0.0;
    for (int i = 0; i < node_num; ++i) max_eig_bound = std::max(max_eig_bound, H.row(i).cwiseAbs().sum());
    const double zero_tol = 1e-6 * max_eig_bound;

    // A connected network has 6 zero modes (3 translations, 3 rotations), and
    // every disconnected part adds its own. They are known exactly, so they are
    // moved to the top of the spectrum (H + bound * Q Q') instead of being
    // computed: an iterative solver can miss copies of a repeated eigenvalue.
    // The other eigenpairs do not change.
    vector<int> part_size;
    const int rigid = deflate_rigid_body_modes(H, nodes, component, parts, max_eig_bound, part_size);

    if (parts > 1) {
        cerr << "warning: the network (Rcut = " << Rcut << ") has " << parts << " disconnected parts:";
        int shown = 0;
        for (int p = 0; p < parts && shown < 10; ++p, ++shown) {
            const Node& first = nodes[std::find(component.begin(), component.end(), p) - component.begin()];
            cerr << "\n  part " << p + 1 << ": " << part_size[p] << " node(s), first node " << first.name;
        }
        if (parts > shown) cerr << "\n  ...";
        cerr << "\n  each part moves as a separate rigid body; consider a larger Rcut\n";
    }

    // Compute the slowest remaining modes. Floppy nodes (held by fewer than 3
    // springs) still give zero modes; if some turn up, ask again for more, so
    // that n non-zero modes are returned.
    Eigen::VectorXd evalues;  // ascending
    Eigen::MatrixXd evec;     // one column per eigenvalue
    int floppy = 0;
    const int max_nev = std::max(node_num - rigid - 1, 0);  // stay below the shifted rigid-body modes
    int guess = 0;  // expected number of floppy zero modes
    for (int attempt = 0;; ++attempt) {
        int nev = guess + slowmodes;
        const bool capped = nev >= max_nev;
        if (capped) nev = max_nev;
        if (!solve_slowest(H, nev, evalues, evec)) {
            cerr << "Eigen decomposition failed\n";
            return 1;
        }
        floppy = 0;
        for (int i = 0; i < evalues.size(); ++i) {
            if (std::fabs(evalues(i)) <= zero_tol) ++floppy;
        }
        if (nev - floppy >= slowmodes || capped || attempt >= 30) break;
        // Not enough non-zero modes: ask for more. If every mode was zero,
        // the floppy count is unknown, so double the request.
        guess = (floppy == nev) ? 2 * nev : floppy;
        if (guess + slowmodes <= nev) guess = nev;
    }
    if (evalues.size() - floppy < slowmodes) {
        cerr << "warning: only " << evalues.size() - floppy << " non-zero modes could be computed\n";
    }

    const int zero_modes = rigid + floppy;
    if (zero_modes != 6) {
        // The iterative solver may return only some copies of a repeated zero
        // eigenvalue, so floppy modes give a lower bound on the count.
        cerr << "warning: " << (floppy > 0 ? "at least " : "") << zero_modes
             << " zero-frequency modes found (6 expected for one connected network";
        if (rigid != 6) cerr << ", " << rigid << " from the rigid-body motions of its parts";
        cerr << ")\n";
        if (floppy > 0) {
            int weak = 0;
            for (int i = 0; i < amino_num; ++i) {
                if (springs[i] < 3) {
                    if (weak < 10) {
                        cerr << "  node " << nodes[i].name << " has only " << springs[i] << " spring(s)\n";
                    }
                    ++weak;
                }
            }
            cerr << "  extra zero modes are floppy internal motions";
            if (weak > 0) cerr << "; " << weak << " node(s) have fewer than 3 springs";
            cerr << "; use a larger Rcut (anm counts them exactly)\n";
        }
        cerr << "note: the slow-mode output starts at the first non-zero mode\n";
    }

    // Eigenvalues, ascending: the rigid-body modes (exactly 0), then the computed ones
    {
        ofstream EigenValOut(file_name + "_eigenval.txt");
        EigenValOut << fixed << setprecision(5);
        int index = 0;
        for (int i = 0; i < rigid; ++i)
            EigenValOut << ++index << '\t' << 0.0 << '\n';
        for (int i = 0; i < evalues.size(); ++i)
            EigenValOut << ++index << '\t' << evalues(i) << '\n';
    }

    // Eigenvectors of the non-zero modes, slowest first: one line per coordinate
    {
        ofstream EigenVecOut(file_name + "_eigenvec.txt");
        EigenVecOut << fixed << setprecision(5);
        for (int row = 0; row < node_num; ++row) {
            if (select_chain && !is_selected_node[row / 3])
                continue;
            for (int col = floppy; col < evec.cols(); ++col)
                EigenVecOut << setw(11) << evec(row, col);
            EigenVecOut << '\n';
        }
    }

    if (out_cv) {
        const auto cv = calcCV(amino_num, evec, evalues, floppy);
        ofstream CVOut(file_name + "_cv.txt");
        for (int i = 0; i < amino_num; ++i) {
            for (int j = 0; j < amino_num; ++j)
                CVOut << setw(14) << cv[i][j] << ' ';
            CVOut << '\n';
        }
    }

    return 0;
}

// Computes the nev smallest eigenvalues of the symmetric matrix H, returned
// in ascending order with their eigenvectors as columns. Retries with a
// larger Krylov subspace if the solver does not converge.
bool solve_slowest(const Eigen::MatrixXd& H, int nev, Eigen::VectorXd& evalues, Eigen::MatrixXd& evec) {
    const int n = static_cast<int>(H.rows());
    if (nev < 1) {
        evalues.resize(0);
        evec.resize(n, 0);
        return true;
    }

    DenseSymMatProd<double> op(H);
    int ncv = std::min(2 * nev, n);  // Krylov subspace size, nev < ncv <= n

    for (int attempt = 0; attempt < 3; ++attempt) {
        SymEigsSolver<double, SMALLEST_MAGN, DenseSymMatProd<double>> eigs(&op, nev, ncv);
        eigs.init();
        eigs.compute(5000, 1e-10, SMALLEST_ALGE);
        if (eigs.info() == SUCCESSFUL) {
            // SMALLEST_ALGE sort gives ascending order
            evalues = eigs.eigenvalues();
            evec = eigs.eigenvectors();
            return true;
        }
        if (ncv == n) break;
        ncv = std::min(2 * ncv, n);
        cerr << "note: eigensolver did not converge, retrying with a larger subspace (" << ncv << ")\n";
    }
    return false;
}

// Covariance of the node fluctuations over the non-zero computed modes:
// C_ij = sum_k (v_ik . v_jk) / lambda_k, where v_ik is node i's 3-vector in mode k.
// Scaled so that the mean absolute value is 0.5.
vector<vector<double>> calcCV(int amino_num, const Eigen::MatrixXd& evec, const Eigen::VectorXd& evalues, int first_mode) {
    vector<vector<double>> mat(amino_num, vector<double>(amino_num, 0.0));

    for (int mode = first_mode; mode < evec.cols(); ++mode) {
        const double inv = 1.0 / evalues(mode);
        for (int i = 0; i < amino_num; ++i) {
            const double xi = evec(3 * i, mode), yi = evec(3 * i + 1, mode), zi = evec(3 * i + 2, mode);
            for (int j = 0; j < amino_num; ++j) {
                mat[i][j] += (xi * evec(3 * j, mode) + yi * evec(3 * j + 1, mode) + zi * evec(3 * j + 2, mode)) * inv;
            }
        }
    }

    double ave = 0.0;
    for (int i = 0; i < amino_num; ++i)
        for (int j = 0; j < amino_num; ++j)
            ave += std::fabs(mat[i][j]);
    ave /= static_cast<double>(amino_num) * amino_num;

    if (ave > 0.0) {
        const double factor = 0.5 / ave;
        for (auto& row : mat)
            for (double& v : row) v *= factor;
    }
    return mat;
}

// Chains for -c: "A,B" or "chainA,chainB" with commas; otherwise one chain per character ("AB").
vector<string> parse_chains(const string& arg) {
    vector<string> out;
    if (arg.find(',') != string::npos) {
        size_t pos = 0;
        while (pos <= arg.size()) {
            const size_t comma = std::min(arg.find(',', pos), arg.size());
            const string_view id = trim(string_view(arg).substr(pos, comma - pos));
            if (!id.empty()) out.emplace_back(id);
            pos = comma + 1;
        }
    } else {
        for (char c : arg) out.emplace_back(1, c);
    }
    return out;
}

// Builds the rigid-body motions of each disconnected part (3 translations and
// 3 rotations about its centre), orthonormalizes them, and adds
// sigma * q q' to H for each one. That moves these zero modes to eigenvalue
// sigma and leaves the other eigenpairs of H unchanged. A single node has
// only 3 rigid-body modes, and two nodes or a collinear part only 5: the
// rotations that move nothing are dropped. Returns the number of modes moved,
// and the number of nodes in each part.
int deflate_rigid_body_modes(Eigen::MatrixXd& H, const vector<Node>& nodes, const vector<int>& component,
                             int parts, double sigma, vector<int>& part_size) {
    vector<vector<int>> members(parts);
    for (int i = 0; i < static_cast<int>(nodes.size()); ++i) members[component[i]].push_back(i);

    part_size.assign(parts, 0);
    int moved = 0;
    for (int p = 0; p < parts; ++p) {
        const vector<int>& m = members[p];
        const int s = static_cast<int>(m.size());
        part_size[p] = s;

        double cx = 0.0, cy = 0.0, cz = 0.0;
        for (int i : m) { cx += nodes[i].x; cy += nodes[i].y; cz += nodes[i].z; }
        cx /= s; cy /= s; cz /= s;

        // Candidate motions over the part's 3s coordinates
        Eigen::MatrixXd cand = Eigen::MatrixXd::Zero(3 * s, 6);
        for (int k = 0; k < s; ++k) {
            const double rx = nodes[m[k]].x - cx, ry = nodes[m[k]].y - cy, rz = nodes[m[k]].z - cz;
            cand(3 * k, 0) = 1.0;                                    // translation x
            cand(3 * k + 1, 1) = 1.0;                                // translation y
            cand(3 * k + 2, 2) = 1.0;                                // translation z
            cand(3 * k + 1, 3) = -rz; cand(3 * k + 2, 3) = ry;       // rotation about x
            cand(3 * k, 4) = rz;      cand(3 * k + 2, 4) = -rx;      // rotation about y
            cand(3 * k, 5) = -ry;     cand(3 * k + 1, 5) = rx;       // rotation about z
        }

        // Modified Gram-Schmidt; drop motions that vanish or repeat others
        Eigen::MatrixXd Q(3 * s, 6);
        int k = 0;
        for (int c = 0; c < 6; ++c) {
            Eigen::VectorXd v = cand.col(c);
            const double norm0 = v.norm();
            if (norm0 == 0.0) continue;
            for (int j = 0; j < k; ++j) v -= Q.col(j).dot(v) * Q.col(j);
            const double norm = v.norm();
            if (norm <= 1e-8 * norm0) continue;
            Q.col(k++) = v / norm;
        }
        Q.conservativeResize(Eigen::NoChange, k);
        moved += k;

        const Eigen::MatrixXd P = sigma * Q * Q.transpose();
        for (int a = 0; a < s; ++a)
            for (int b = 0; b < s; ++b)
                for (int u = 0; u < 3; ++u)
                    for (int w = 0; w < 3; ++w)
                        H(3 * m[a] + u, 3 * m[b] + w) += P(3 * a + u, 3 * b + w);
    }
    return moved;
}

// Picks the file format from the extension (case-insensitive).
// Sets ext_pos to the position of the extension's '.', or npos if it is not recognized.
// .pdb1, .pdb2, ... are the PDB's biological-assembly files.
StructFormat detect_format(const string& path, size_t& ext_pos) {
    ext_pos = string::npos;
    const size_t dot = path.find_last_of('.');
    const size_t slash = path.find_last_of("\\/");
    if (dot == string::npos || (slash != string::npos && dot < slash)) return StructFormat::PDB;

    string ext = path.substr(dot + 1);
    for (char& c : ext) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));

    const bool pdb_assembly = ext.size() > 3 && ext.compare(0, 3, "pdb") == 0 &&
        std::all_of(ext.begin() + 3, ext.end(), [](unsigned char c) { return std::isdigit(c) != 0; });

    if (ext == "pdb" || ext == "ent" || pdb_assembly) {
        ext_pos = dot;
        return StructFormat::PDB;
    }
    if (ext == "cif" || ext == "mmcif") {
        ext_pos = dot;
        return StructFormat::MMCIF;
    }
    return StructFormat::PDB;
}

vector<Node> get_nodes(const string& path, StructFormat fmt, const vector<HetAtm>& hetero, bool use_hetero, bool all_models) {
    return fmt == StructFormat::MMCIF ? get_nodes_cif(path, hetero, use_hetero, all_models)
                                      : get_nodes_pdb(path, hetero, use_hetero, all_models);
}

// Tells the user when a multi-model file (e.g. NMR) was cut down to its first model.
void report_models(const string& path, int models, bool all_models) {
    if (models <= 1) return;
    if (all_models) {
        cerr << "note: " << path << " has " << models << " models; all of them were used\n";
    } else {
        cerr << "note: " << path << " has " << models
             << " models; only the first was used (use -m to use all models)\n";
    }
}

vector<Node> get_nodes_pdb(const string& pdb, const vector<HetAtm>& hetero, bool use_hetero, bool all_models) {
    ifstream PDBfile(pdb);
    if (!PDBfile) {
        cerr << "Can not open file " << pdb << '\n';
        std::exit(1);
    }

    vector<Node> nodes;
    nodes.reserve(512);

    string line;
    string prev_amino;
    int models = 0;           // number of MODEL records seen
    bool skip_model = false;  // inside a model after the first, and -m not given

    // Residue names of each chain's polymer, from SEQRES and MODRES records
    // (they come before the coordinates). Used to tell a modified amino acid
    // in the chain (e.g. MSE) from a ligand.
    map<string, set<string>> polymer;
    int modified = 0;

    while (std::getline(PDBfile, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        const string_view sv(line);

        if (sv.substr(0, 6) == "SEQRES" && line.size() > 19) {
            set<string>& names = polymer[string(trim(sv.substr(11, 1)))];
            size_t pos = 19;
            while (pos < line.size()) {
                const size_t start = line.find_first_not_of(' ', pos);
                if (start == string::npos) break;
                const size_t stop = std::min(line.find(' ', start), line.size());
                names.emplace(line, start, stop - start);
                pos = stop;
            }
            continue;
        }
        if (sv.substr(0, 6) == "MODRES" && line.size() > 16) {
            polymer[string(trim(sv.substr(16, 1)))].emplace(trim(sv.substr(12, 3)));
            continue;
        }

        // MODEL / ENDMDL lines are short, so check them before the length filter.
        if (sv.substr(0, 6) == "MODEL " || sv == "MODEL") {
            ++models;
            skip_model = !all_models && models > 1;
            continue;
        }
        if (sv.substr(0, 6) == "ENDMDL") {
            skip_model = false;
            continue;
        }
        if (skip_model || line.size() < 54) continue;

        const bool is_atom   = (sv.substr(0, 4) == "ATOM");
        const bool is_hetatm = (sv.substr(0, 6) == "HETATM");
        if (!is_atom && !is_hetatm) continue;

        // Columns 18-27: residue name, chain, residue number, insertion code
        const string_view current_amino = sv.substr(17, 10);
        // " CA " (column 14) is a C-alpha; calcium is written "CA  " (column 13).
        const bool is_ca = (sv.substr(12, 4) == " CA ") && (prev_amino != current_amino);

        // Modified amino acids (MSE, SEP, ...) are HETATM records inside the chain.
        bool modified_ca = false;
        if (is_hetatm && is_ca) {
            if (!polymer.empty()) {
                const auto it = polymer.find(string(trim(sv.substr(21, 1))));
                modified_ca = it != polymer.end() && it->second.count(string(trim(sv.substr(17, 3)))) > 0;
            } else {
                // No SEQRES (e.g. a model or MD frame): trust the element column
                const string_view element = line.size() >= 78 ? trim(sv.substr(76, 2)) : string_view();
                modified_ca = element.empty() || element == "C";
            }
        }

        const bool take_atom = (is_atom && is_ca) || modified_ca;
        // Full atom-name field (columns 13-16): two-letter elements such as
        // "FE  " start in column 13, so columns 14-16 alone would miss them.
        const bool take_het  = !take_atom && use_hetero && is_hetatm &&
                               is_selected_hetero(hetero, sv.substr(12, 4), sv.substr(17, 3));

        if (take_atom || take_het) {
            if (modified_ca) ++modified;
            Node n;
            n.protein = take_atom;
            n.name  = string(current_amino);
            n.res   = string(trim(sv.substr(17, 3)));
            n.chain = string(trim(sv.substr(21, 1)));
            n.num   = std::atoi(line.substr(22, 4).c_str());
            n.x     = parse_coord(line, 30, 8);
            n.y     = parse_coord(line, 38, 8);
            n.z     = parse_coord(line, 46, 8);
            nodes.push_back(std::move(n));
            prev_amino = current_amino;
        }
    }

    if (modified > 0) {
        cerr << "note: " << modified << " modified amino acid(s) (HETATM) used as C-alpha nodes\n";
    }
    report_models(pdb, models, all_models);
    return nodes;
}

// ---------------------------------------------------------------------------
// PDBx/mmCIF reader
// ---------------------------------------------------------------------------

// Splits one mmCIF line into tokens. Handles 'quoted' and "quoted" values
// (a quote ends a value only when followed by whitespace or end of line, so
// atom names such as "C4'" work) and stops at a '#' comment.
static void cif_tokenize(const string& line, vector<string>& out) {
    const size_t n = line.size();
    size_t i = 0;
    while (i < n) {
        while (i < n && std::isspace(static_cast<unsigned char>(line[i]))) ++i;
        if (i >= n || line[i] == '#') break;

        const char c = line[i];
        if (c == '\'' || c == '"') {
            size_t j = i + 1;
            while (j < n && !(line[j] == c && (j + 1 == n || std::isspace(static_cast<unsigned char>(line[j + 1]))))) ++j;
            out.emplace_back(line, i + 1, j - i - 1);
            i = j + 1;
        } else {
            size_t j = i;
            while (j < n && !std::isspace(static_cast<unsigned char>(line[j]))) ++j;
            out.emplace_back(line, i, j - i);
            i = j;
        }
    }
}

static inline bool starts_with(string_view s, string_view prefix) {
    return s.size() >= prefix.size() && s.substr(0, prefix.size()) == prefix;
}

// '?' (unknown) and '.' (not applicable) are mmCIF's empty values.
static inline bool cif_is_null(const string& v) {
    return v.empty() || v == "?" || v == ".";
}

// Builds the residue label in the same 10-character layout the PDB reader
// takes from columns 18-27: "RES C NNNNI" (residue, chain, number, insertion code).
static string cif_residue_name(const string& comp, const string& chain, const string& seq, const string& ins) {
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%3s %s%4s%s",
                  comp.c_str(),
                  chain.empty() ? " " : chain.c_str(),
                  seq.c_str(),
                  ins.empty() ? " " : ins.c_str());
    return buf;
}

vector<Node> get_nodes_cif(const string& cif, const vector<HetAtm>& hetero, bool use_hetero, bool all_models) {
    ifstream CIFfile(cif);
    if (!CIFfile) {
        cerr << "Can not open file " << cif << '\n';
        std::exit(1);
    }

    enum class State { Scan, LoopHeader, AtomTags, AtomRows };
    State state = State::Scan;

    vector<string> tags;    // _atom_site.* column names, in file order
    vector<string> tokens;  // values waiting to be grouped into a row
    int c_group = -1, c_atom = -1, c_comp = -1, c_chain = -1, c_seq = -1, c_ins = -1;
    int c_x = -1, c_y = -1, c_z = -1;
    int c_model = -1;
    int c_label_seq = -1, c_type = -1;  // to tell modified amino acids from ligands
    int modified = 0;                   // modified amino acids used as C-alpha nodes

    // Model handling: rows of one model are contiguous in the file.
    int models = 0;      // number of distinct models seen
    string first_model;  // model number of the first row
    string last_model;   // model number of the previous row

    // Prefers the author (auth_*) column, which matches PDB-format numbering,
    // and falls back to the label_* column.
    auto find_col = [&](const char* auth, const char* label) {
        int found = -1;
        for (int i = 0; i < static_cast<int>(tags.size()); ++i) {
            if (tags[i] == auth) return i;
            if (label && tags[i] == label) found = i;
        }
        return found;
    };

    vector<Node> nodes;
    nodes.reserve(512);
    string prev_amino;

    auto process_row = [&](const string* row) {
        if (c_model >= 0) {
            const string& model = row[c_model];
            if (models == 0 || model != last_model) {
                ++models;
                last_model = model;
                if (models == 1) first_model = model;
            }
            if (!all_models && model != first_model) return;
        }

        const string& group = row[c_group];
        const bool is_atom   = (group == "ATOM");
        const bool is_hetatm = (group == "HETATM");
        if (!is_atom && !is_hetatm) return;

        const string& atom  = row[c_atom];
        const string& comp  = row[c_comp];
        const string chain  = (c_chain >= 0 && !cif_is_null(row[c_chain])) ? row[c_chain] : string();
        const string seq    = (c_seq >= 0 && !cif_is_null(row[c_seq])) ? row[c_seq] : string();
        const string ins    = (c_ins >= 0 && !cif_is_null(row[c_ins])) ? row[c_ins] : string();
        const string current_amino = cif_residue_name(comp, chain, seq, ins);

        const bool is_ca = (atom == "CA") && (prev_amino != current_amino);

        // Modified amino acids (MSE, SEP, ...) are HETATM rows inside the chain:
        // unlike ligands and ions they have a label_seq_id. Without that column,
        // fall back to the element, which tells a C-alpha from calcium.
        bool modified_ca = false;
        if (is_hetatm && is_ca) {
            if (c_label_seq >= 0) {
                modified_ca = !cif_is_null(row[c_label_seq]);
            } else {
                modified_ca = c_type < 0 || row[c_type] == "C";
            }
        }

        const bool take_atom = (is_atom && is_ca) || modified_ca;
        const bool take_het  = !take_atom && use_hetero && is_hetatm && is_selected_hetero(hetero, atom, comp);

        if (take_atom || take_het) {
            if (modified_ca) ++modified;
            Node n;
            n.protein = take_atom;
            n.name  = current_amino;
            n.res   = comp;
            n.chain = chain;
            n.num   = std::atoi(seq.c_str());
            n.x     = std::strtod(row[c_x].c_str(), nullptr);
            n.y     = std::strtod(row[c_y].c_str(), nullptr);
            n.z     = std::strtod(row[c_z].c_str(), nullptr);
            nodes.push_back(std::move(n));
            prev_amino = current_amino;
        }
    };

    string line;
    while (std::getline(CIFfile, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();

        const string_view trimmed = trim(line);

        if (state == State::Scan) {
            if (starts_with(trimmed, "loop_")) state = State::LoopHeader;
            continue;
        }

        if (state == State::LoopHeader || state == State::AtomTags) {
            if (starts_with(trimmed, "_atom_site.")) {
                string_view tag = trimmed.substr(11);
                tag = tag.substr(0, tag.find_first_of(" \t"));
                tags.emplace_back(tag);
                state = State::AtomTags;
                continue;
            }
            if (state == State::LoopHeader) {
                // A different category's loop: keep scanning.
                state = starts_with(trimmed, "loop_") ? State::LoopHeader : State::Scan;
                continue;
            }

            // First data line: resolve the columns we need.
            c_group = find_col("group_PDB", nullptr);
            c_atom  = find_col("auth_atom_id", "label_atom_id");
            c_comp  = find_col("auth_comp_id", "label_comp_id");
            c_chain = find_col("auth_asym_id", "label_asym_id");
            c_seq   = find_col("auth_seq_id", "label_seq_id");
            c_ins   = find_col("pdbx_PDB_ins_code", nullptr);
            c_x     = find_col("Cartn_x", nullptr);
            c_y     = find_col("Cartn_y", nullptr);
            c_z     = find_col("Cartn_z", nullptr);
            c_model = find_col("pdbx_PDB_model_num", nullptr);
            c_label_seq = find_col("label_seq_id", nullptr);
            c_type  = find_col("type_symbol", nullptr);
            if (c_group < 0 || c_atom < 0 || c_comp < 0 || c_x < 0 || c_y < 0 || c_z < 0) {
                cerr << "mmCIF file " << cif << " is missing required _atom_site columns\n";
                std::exit(1);
            }
            state = State::AtomRows;
        }

        // State::AtomRows
        if (trimmed.empty() || trimmed[0] == '#') continue;
        if (starts_with(trimmed, "loop_") || trimmed[0] == '_' ||
            starts_with(trimmed, "data_") || starts_with(trimmed, "save_")) {
            break;  // end of the _atom_site loop
        }

        if (line[0] == ';') {
            // Multi-line text value: everything up to a line holding only ';'.
            string text = line.substr(1);
            while (std::getline(CIFfile, line)) {
                if (!line.empty() && line.back() == '\r') line.pop_back();
                if (!line.empty() && line[0] == ';') break;
                text += '\n';
                text += line;
            }
            tokens.push_back(std::move(text));
        } else {
            cif_tokenize(line, tokens);
        }

        // A row may span several lines; consume every complete row collected so far.
        const size_t ncols = tags.size();
        size_t used = 0;
        while (tokens.size() - used >= ncols) {
            process_row(tokens.data() + used);
            used += ncols;
        }
        tokens.erase(tokens.begin(), tokens.begin() + static_cast<ptrdiff_t>(used));
    }

    if (tags.empty()) {
        cerr << "No _atom_site loop found in mmCIF file " << cif << '\n';
        std::exit(1);
    }

    if (modified > 0) {
        cerr << "note: " << modified << " modified amino acid(s) (HETATM) used as C-alpha nodes\n";
    }
    report_models(cif, models, all_models);
    return nodes;
}

vector<HetAtm> read_hetero(const string& hetero_file_name) {
    ifstream Fhet(hetero_file_name);
    if (!Fhet) {
        cerr << "can not open hetero atom file name " << hetero_file_name << '\n';
        std::exit(1);
    }

    vector<HetAtm> hetero;
    HetAtm tmp;
    while (Fhet >> tmp.atom >> tmp.mono) {
        hetero.push_back(tmp);
    }
    if (hetero.empty()) {
        cerr << "warning: no hetero atoms listed in " << hetero_file_name << '\n';
    }
    return hetero;
}

// Both fields are compared without surrounding blanks: PDB atom names may
// start in column 13 or 14, and residue names such as " ZN" are right-justified.
bool is_selected_hetero(const vector<HetAtm>& hetero, string_view atom_field, string_view mono_field) {
    const string_view atom = trim(atom_field);
    const string_view mono = trim(mono_field);
    if (atom.empty()) return false;

    for (const auto& h : hetero) {
        if (h.atom == atom && h.mono == mono)
            return true;
    }
    return false;
}
