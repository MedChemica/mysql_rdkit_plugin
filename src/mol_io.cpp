// Copyright 2026 MedChemica Limited
// SPDX-License-Identifier: GPL-2.0-or-later

#include "mol_io.h"
#include <RDGeneral/versions.h>
#include <GraphMol/GraphMol.h>
#include <GraphMol/MolPickler.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/SmilesParse/SmilesWrite.h>
#include <GraphMol/SmilesParse/SmartsWrite.h>
#include <GraphMol/FileParsers/FileParsers.h>
#include <GraphMol/Substruct/SubstructMatch.h>
#include <GraphMol/Fingerprints/Fingerprints.h>
#include <GraphMol/Fingerprints/MorganFingerprints.h>
#include <DataStructs/ExplicitBitVect.h>
#include <DataStructs/BitOps.h>
#include <memory>
#include <stdexcept>
#include <vector>

namespace medchemica {

std::string rdkit_version() {
    return RDKit::rdkitVersion;
}

std::string mol_from_smiles(const std::string& smiles) {
    std::unique_ptr<RDKit::RWMol> mol(RDKit::SmilesToMol(smiles));
    if (!mol) {
        throw std::invalid_argument("Invalid SMILES: " + smiles);
    }
    std::string pickle;
    RDKit::MolPickler::pickleMol(*mol, pickle);
    return pickle;
}

std::string mol_from_molblock(const std::string& ctab) {
    std::unique_ptr<RDKit::RWMol> mol(RDKit::MolBlockToMol(ctab));
    if (!mol) {
        throw std::invalid_argument("Invalid CTAB");
    }
    std::string pickle;
    RDKit::MolPickler::pickleMol(*mol, pickle);
    return pickle;
}

std::string mol_to_smiles(const std::string& mol_pickle) {
    RDKit::RWMol mol;
    RDKit::MolPickler::molFromPickle(mol_pickle, mol);
    return RDKit::MolToSmiles(mol);
}

std::string mol_to_smarts(const std::string& mol_pickle) {
    RDKit::RWMol mol;
    RDKit::MolPickler::molFromPickle(mol_pickle, mol);
    return RDKit::MolToSmarts(mol);
}

bool mol_is_valid(const std::string& smiles) {
    try {
        std::unique_ptr<RDKit::RWMol> mol(RDKit::SmilesToMol(smiles));
        return mol != nullptr;
    } catch (...) {
        return false;
    }
}

std::string mol_from_smarts(const std::string& smarts) {
    std::unique_ptr<RDKit::RWMol> mol(RDKit::SmartsToMol(smarts));
    if (!mol) {
        throw std::invalid_argument("Invalid SMARTS: " + smarts);
    }
    std::string pickle;
    RDKit::MolPickler::pickleMol(*mol, pickle);
    return pickle;
}

std::string mol_substruct_fp(const RDKit::RWMol& mol) {
    std::unique_ptr<ExplicitBitVect> fp(RDKit::PatternFingerprintMol(mol));
    return fp->toString();
}

std::string mol_substruct_fp(const std::string& mol_pickle) {
    RDKit::RWMol mol;
    RDKit::MolPickler::molFromPickle(mol_pickle, mol);
    return mol_substruct_fp(mol);
}

bool mol_fp_contains(const std::string& mol_fp, const std::string& pattern_fp) {
    ExplicitBitVect mol_bv(mol_fp);
    ExplicitBitVect pattern_bv(pattern_fp);
    return AllProbeBitsMatch(pattern_bv, mol_bv);
}

bool mol_substruct(const std::string& mol_pickle, const RDKit::RWMol& pattern) {
    RDKit::RWMol mol;
    RDKit::MolPickler::molFromPickle(mol_pickle, mol);
    RDKit::MatchVectType match;
    return RDKit::SubstructMatch(mol, pattern, match);
}

bool mol_substruct(const std::string& mol_pickle, const std::string& pattern_pickle) {
    RDKit::RWMol pattern;
    RDKit::MolPickler::molFromPickle(pattern_pickle, pattern);
    return mol_substruct(mol_pickle, pattern);
}

long long mol_substruct_count(const std::string& mol_pickle, const RDKit::RWMol& pattern) {
    RDKit::RWMol mol;
    RDKit::MolPickler::molFromPickle(mol_pickle, mol);
    std::vector<RDKit::MatchVectType> matches;
    RDKit::SubstructMatch(mol, pattern, matches, true);
    return static_cast<long long>(matches.size());
}

long long mol_substruct_count(const std::string& mol_pickle, const std::string& pattern_pickle) {
    RDKit::RWMol pattern;
    RDKit::MolPickler::molFromPickle(pattern_pickle, pattern);
    return mol_substruct_count(mol_pickle, pattern);
}

std::string mol_morgan_fp(const RDKit::RWMol& mol) {
    std::unique_ptr<ExplicitBitVect> fp(
        RDKit::MorganFingerprints::getFingerprintAsBitVect(mol, 2, 2048));
    return fp->toString();
}

std::string mol_morgan_fp(const std::string& mol_pickle) {
    RDKit::RWMol mol;
    RDKit::MolPickler::molFromPickle(mol_pickle, mol);
    return mol_morgan_fp(mol);
}

double mol_morgan_tanimoto(const std::string& fp1, const std::string& fp2) {
    ExplicitBitVect bv1(fp1);
    ExplicitBitVect bv2(fp2);
    return TanimotoSimilarity(bv1, bv2);
}

}
