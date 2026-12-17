// Copyright 2026 MedChemica Limited
// SPDX-License-Identifier: GPL-2.0-or-later

#ifndef MEDCHEMICA_MOL_IO_H
#define MEDCHEMICA_MOL_IO_H

#include <string>

namespace RDKit { class RWMol; }

namespace medchemica {

std::string rdkit_version();

std::string mol_from_smiles(const std::string& smiles);
std::string mol_from_molblock(const std::string& ctab);
std::string mol_from_smarts(const std::string& smarts);
std::string mol_to_smiles(const std::string& mol_pickle);
std::string mol_to_smarts(const std::string& mol_pickle);
bool mol_is_valid(const std::string& smiles);
std::string mol_substruct_fp(const std::string& mol_pickle);
std::string mol_substruct_fp(const RDKit::RWMol& mol);
bool mol_fp_contains(const std::string& mol_fp, const std::string& pattern_fp);
bool mol_substruct(const std::string& mol_pickle, const std::string& pattern_pickle);
bool mol_substruct(const std::string& mol_pickle, const RDKit::RWMol& pattern);
long long mol_substruct_count(const std::string& mol_pickle, const std::string& pattern_pickle);
long long mol_substruct_count(const std::string& mol_pickle, const RDKit::RWMol& pattern);
std::string mol_morgan_fp(const std::string& mol_pickle);
std::string mol_morgan_fp(const RDKit::RWMol& mol);
double mol_morgan_tanimoto(const std::string& fp1, const std::string& fp2);

}

#endif
