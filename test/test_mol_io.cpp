// Copyright 2026 MedChemica Limited
// SPDX-License-Identifier: GPL-2.0-or-later

#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include "mol_io.h"
#include <GraphMol/GraphMol.h>
#include <GraphMol/MolPickler.h>
#include <DataStructs/ExplicitBitVect.h>

TEST_CASE("rdkit_version returns non-empty string", "[mol_io]") {
    std::string version = medchemica::rdkit_version();
    REQUIRE_FALSE(version.empty());
}

TEST_CASE("rdkit_version matches expected format", "[mol_io]") {
    std::string version = medchemica::rdkit_version();
    REQUIRE_THAT(version, Catch::Matchers::ContainsSubstring("."));
}

TEST_CASE("mol_from_smiles produces non-empty pickle", "[mol_io]") {
    std::string pickle = medchemica::mol_from_smiles("c1ccccc1");
    REQUIRE_FALSE(pickle.empty());
}

TEST_CASE("mol_from_smiles round-trips through mol_to_smiles", "[mol_io]") {
    std::string pickle = medchemica::mol_from_smiles("c1ccccc1");
    std::string smiles = medchemica::mol_to_smiles(pickle);
    REQUIRE(smiles == "c1ccccc1");
}

TEST_CASE("mol_from_smiles canonicalizes input", "[mol_io]") {
    std::string pickle = medchemica::mol_from_smiles("C(=O)O");
    std::string canonical = medchemica::mol_to_smiles(pickle);
    REQUIRE(canonical == "O=CO");
}

TEST_CASE("mol_from_smiles with ethanol", "[mol_io]") {
    std::string pickle = medchemica::mol_from_smiles("CCO");
    std::string smiles = medchemica::mol_to_smiles(pickle);
    REQUIRE(smiles == "CCO");
}

TEST_CASE("mol_from_smiles throws on invalid SMILES", "[mol_io]") {
    REQUIRE_THROWS_AS(medchemica::mol_from_smiles("not_a_molecule!!!"),
                      std::invalid_argument);
}

TEST_CASE("mol_from_smiles accepts empty string as empty molecule", "[mol_io]") {
    std::string pickle = medchemica::mol_from_smiles("");
    REQUIRE_FALSE(pickle.empty());
}

TEST_CASE("mol_from_molblock parses valid CTAB", "[mol_io]") {
    std::string ctab =
        "\n"
        "     RDKit          2D\n"
        "\n"
        "  2  1  0  0  0  0  0  0  0  0999 V2000\n"
        "    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
        "    1.5000    0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0\n"
        "  1  2  1  0\n"
        "M  END\n";
    std::string pickle = medchemica::mol_from_molblock(ctab);
    REQUIRE_FALSE(pickle.empty());
    std::string smiles = medchemica::mol_to_smiles(pickle);
    REQUIRE(smiles == "CO");
}

TEST_CASE("mol_from_molblock throws on invalid CTAB", "[mol_io]") {
    REQUIRE_THROWS(medchemica::mol_from_molblock("not a ctab"));
}

TEST_CASE("mol_to_smarts returns non-empty string", "[mol_io]") {
    std::string pickle = medchemica::mol_from_smiles("c1ccccc1");
    std::string smarts = medchemica::mol_to_smarts(pickle);
    REQUIRE_FALSE(smarts.empty());
}

TEST_CASE("mol_to_smarts uses atomic number notation for benzene", "[mol_io]") {
    std::string pickle = medchemica::mol_from_smiles("c1ccccc1");
    std::string smarts = medchemica::mol_to_smarts(pickle);
    REQUIRE_THAT(smarts, Catch::Matchers::ContainsSubstring("#6"));
}

TEST_CASE("mol_is_valid returns true for valid SMILES", "[mol_io]") {
    REQUIRE(medchemica::mol_is_valid("c1ccccc1"));
    REQUIRE(medchemica::mol_is_valid("CCO"));
    REQUIRE(medchemica::mol_is_valid("CC(=O)Oc1ccccc1C(=O)O"));
}

TEST_CASE("mol_is_valid returns false for invalid SMILES", "[mol_io]") {
    REQUIRE_FALSE(medchemica::mol_is_valid("not_a_molecule!!!"));
    REQUIRE_FALSE(medchemica::mol_is_valid("C(C)("));
    REQUIRE_FALSE(medchemica::mol_is_valid("[invalid"));
}

TEST_CASE("mol_is_valid returns true for empty SMILES", "[mol_io]") {
    REQUIRE(medchemica::mol_is_valid(""));
}

TEST_CASE("mol_from_smarts produces non-empty pickle", "[mol_io]") {
    std::string pickle = medchemica::mol_from_smarts("[OH]");
    REQUIRE_FALSE(pickle.empty());
}

TEST_CASE("mol_from_smarts throws on invalid SMARTS", "[mol_io]") {
    REQUIRE_THROWS_AS(medchemica::mol_from_smarts("[invalid"),
                      std::invalid_argument);
}

TEST_CASE("mol_substruct: toluene contains benzene", "[mol_io]") {
    std::string toluene = medchemica::mol_from_smiles("Cc1ccccc1");
    std::string benzene = medchemica::mol_from_smiles("c1ccccc1");
    REQUIRE(medchemica::mol_substruct(toluene, benzene));
}

TEST_CASE("mol_substruct: ethanol matches hydroxyl SMARTS", "[mol_io]") {
    std::string ethanol = medchemica::mol_from_smiles("CCO");
    std::string oh_pattern = medchemica::mol_from_smarts("[OH]");
    REQUIRE(medchemica::mol_substruct(ethanol, oh_pattern));
}

TEST_CASE("mol_substruct: aspirin matches carboxylic acid SMARTS", "[mol_io]") {
    std::string aspirin = medchemica::mol_from_smiles("CC(=O)Oc1ccccc1C(=O)O");
    std::string carboxyl = medchemica::mol_from_smarts("[CX3](=O)[OX2H1]");
    REQUIRE(medchemica::mol_substruct(aspirin, carboxyl));
}

TEST_CASE("mol_substruct: ethanol does not contain benzene", "[mol_io]") {
    std::string ethanol = medchemica::mol_from_smiles("CCO");
    std::string benzene = medchemica::mol_from_smiles("c1ccccc1");
    REQUIRE_FALSE(medchemica::mol_substruct(ethanol, benzene));
}

TEST_CASE("mol_substruct_count: catechol has 2 hydroxyl groups", "[mol_io]") {
    std::string catechol = medchemica::mol_from_smiles("Oc1ccccc1O");
    std::string oh_pattern = medchemica::mol_from_smarts("[OH]");
    REQUIRE(medchemica::mol_substruct_count(catechol, oh_pattern) == 2);
}

TEST_CASE("mol_substruct_count: ethanol has 1 hydroxyl", "[mol_io]") {
    std::string ethanol = medchemica::mol_from_smiles("CCO");
    std::string oh_pattern = medchemica::mol_from_smarts("[OH]");
    REQUIRE(medchemica::mol_substruct_count(ethanol, oh_pattern) == 1);
}

TEST_CASE("mol_substruct_count: methane has 0 hydroxyl groups", "[mol_io]") {
    std::string methane = medchemica::mol_from_smiles("C");
    std::string oh_pattern = medchemica::mol_from_smarts("[OH]");
    REQUIRE(medchemica::mol_substruct_count(methane, oh_pattern) == 0);
}

TEST_CASE("mol_substruct_count: naphthalene has 2 benzene rings", "[mol_io]") {
    std::string naphthalene = medchemica::mol_from_smiles("c1ccc2ccccc2c1");
    std::string benzene = medchemica::mol_from_smiles("c1ccccc1");
    REQUIRE(medchemica::mol_substruct_count(naphthalene, benzene) == 2);
}

TEST_CASE("mol_substruct_fp returns non-empty fingerprint", "[mol_io]") {
    std::string benzene = medchemica::mol_from_smiles("c1ccccc1");
    std::string fp = medchemica::mol_substruct_fp(benzene);
    REQUIRE_FALSE(fp.empty());
}

TEST_CASE("mol_substruct_fp produces valid ExplicitBitVect", "[mol_io]") {
    std::string benzene = medchemica::mol_from_smiles("c1ccccc1");
    std::string fp = medchemica::mol_substruct_fp(benzene);
    ExplicitBitVect bv(fp);
    REQUIRE(bv.getNumBits() == 2048);
    REQUIRE(bv.getNumOnBits() > 0);
}

TEST_CASE("mol_fp_contains: toluene fp contains benzene fp", "[mol_io]") {
    std::string toluene = medchemica::mol_from_smiles("Cc1ccccc1");
    std::string benzene = medchemica::mol_from_smiles("c1ccccc1");
    std::string tol_fp = medchemica::mol_substruct_fp(toluene);
    std::string ben_fp = medchemica::mol_substruct_fp(benzene);
    REQUIRE(medchemica::mol_fp_contains(tol_fp, ben_fp));
}

TEST_CASE("mol_fp_contains: ethanol fp does not contain benzene fp", "[mol_io]") {
    std::string ethanol = medchemica::mol_from_smiles("CCO");
    std::string benzene = medchemica::mol_from_smiles("c1ccccc1");
    std::string eth_fp = medchemica::mol_substruct_fp(ethanol);
    std::string ben_fp = medchemica::mol_substruct_fp(benzene);
    REQUIRE_FALSE(medchemica::mol_fp_contains(eth_fp, ben_fp));
}

TEST_CASE("mol_fp_contains: aspirin fp contains carboxylic acid SMARTS fp", "[mol_io]") {
    std::string aspirin = medchemica::mol_from_smiles("CC(=O)Oc1ccccc1C(=O)O");
    std::string carboxyl = medchemica::mol_from_smarts("[CX3](=O)[OX2H1]");
    std::string asp_fp = medchemica::mol_substruct_fp(aspirin);
    std::string car_fp = medchemica::mol_substruct_fp(carboxyl);
    REQUIRE(medchemica::mol_fp_contains(asp_fp, car_fp));
}

TEST_CASE("mol_substruct with pre-parsed pattern: toluene contains benzene", "[mol_io]") {
    std::string toluene = medchemica::mol_from_smiles("Cc1ccccc1");
    std::string benzene_pickle = medchemica::mol_from_smiles("c1ccccc1");
    RDKit::RWMol benzene;
    RDKit::MolPickler::molFromPickle(benzene_pickle, benzene);
    REQUIRE(medchemica::mol_substruct(toluene, benzene));
}

TEST_CASE("mol_substruct with pre-parsed pattern: ethanol does not contain benzene", "[mol_io]") {
    std::string ethanol = medchemica::mol_from_smiles("CCO");
    std::string benzene_pickle = medchemica::mol_from_smiles("c1ccccc1");
    RDKit::RWMol benzene;
    RDKit::MolPickler::molFromPickle(benzene_pickle, benzene);
    REQUIRE_FALSE(medchemica::mol_substruct(ethanol, benzene));
}

TEST_CASE("mol_substruct_count with pre-parsed pattern: catechol has 2 OH", "[mol_io]") {
    std::string catechol = medchemica::mol_from_smiles("Oc1ccccc1O");
    std::string oh_pickle = medchemica::mol_from_smarts("[OH]");
    RDKit::RWMol oh;
    RDKit::MolPickler::molFromPickle(oh_pickle, oh);
    REQUIRE(medchemica::mol_substruct_count(catechol, oh) == 2);
}

TEST_CASE("mol_substruct_count with pre-parsed pattern: methane has 0 OH", "[mol_io]") {
    std::string methane = medchemica::mol_from_smiles("C");
    std::string oh_pickle = medchemica::mol_from_smarts("[OH]");
    RDKit::RWMol oh;
    RDKit::MolPickler::molFromPickle(oh_pickle, oh);
    REQUIRE(medchemica::mol_substruct_count(methane, oh) == 0);
}

TEST_CASE("mol_substruct_fp from RWMol matches pickle overload", "[mol_io]") {
    std::string pickle = medchemica::mol_from_smiles("c1ccccc1");
    RDKit::RWMol mol;
    RDKit::MolPickler::molFromPickle(pickle, mol);
    REQUIRE(medchemica::mol_substruct_fp(mol) == medchemica::mol_substruct_fp(pickle));
}

TEST_CASE("mol_substruct_fp works on SMARTS query mol", "[mol_io]") {
    std::string smarts_pickle = medchemica::mol_from_smarts("[OH]");
    RDKit::RWMol query;
    RDKit::MolPickler::molFromPickle(smarts_pickle, query);
    std::string fp = medchemica::mol_substruct_fp(query);
    REQUIRE_FALSE(fp.empty());
    ExplicitBitVect bv(fp);
    REQUIRE(bv.getNumOnBits() > 0);
}

TEST_CASE("mol_substruct_fp screening: pattern bits subset of matching mol bits", "[mol_io]") {
    std::string smarts_pickle = medchemica::mol_from_smarts("[OH]");
    RDKit::RWMol query;
    RDKit::MolPickler::molFromPickle(smarts_pickle, query);
    std::string query_fp = medchemica::mol_substruct_fp(query);

    std::string ethanol = medchemica::mol_from_smiles("CCO");
    std::string ethanol_fp = medchemica::mol_substruct_fp(ethanol);

    REQUIRE(medchemica::mol_fp_contains(ethanol_fp, query_fp));
}

TEST_CASE("mol_morgan_fp returns non-empty fingerprint", "[mol_io]") {
    std::string benzene = medchemica::mol_from_smiles("c1ccccc1");
    std::string fp = medchemica::mol_morgan_fp(benzene);
    REQUIRE_FALSE(fp.empty());
}

TEST_CASE("mol_morgan_fp produces valid ExplicitBitVect with 2048 bits", "[mol_io]") {
    std::string benzene = medchemica::mol_from_smiles("c1ccccc1");
    std::string fp = medchemica::mol_morgan_fp(benzene);
    ExplicitBitVect bv(fp);
    REQUIRE(bv.getNumBits() == 2048);
    REQUIRE(bv.getNumOnBits() > 0);
}

TEST_CASE("mol_morgan_fp from RWMol matches pickle overload", "[mol_io]") {
    std::string pickle = medchemica::mol_from_smiles("c1ccccc1");
    RDKit::RWMol mol;
    RDKit::MolPickler::molFromPickle(pickle, mol);
    REQUIRE(medchemica::mol_morgan_fp(mol) == medchemica::mol_morgan_fp(pickle));
}

TEST_CASE("mol_morgan_tanimoto: identical molecules have similarity 1.0", "[mol_io]") {
    std::string benzene = medchemica::mol_from_smiles("c1ccccc1");
    std::string fp = medchemica::mol_morgan_fp(benzene);
    REQUIRE(medchemica::mol_morgan_tanimoto(fp, fp) == Catch::Approx(1.0));
}

TEST_CASE("mol_morgan_tanimoto: toluene and benzene are similar but not identical", "[mol_io]") {
    std::string toluene_fp = medchemica::mol_morgan_fp(medchemica::mol_from_smiles("Cc1ccccc1"));
    std::string benzene_fp = medchemica::mol_morgan_fp(medchemica::mol_from_smiles("c1ccccc1"));
    double sim = medchemica::mol_morgan_tanimoto(toluene_fp, benzene_fp);
    REQUIRE(sim > 0.1);
    REQUIRE(sim < 1.0);
}

TEST_CASE("mol_morgan_tanimoto: benzene and ethanol have low similarity", "[mol_io]") {
    std::string benzene_fp = medchemica::mol_morgan_fp(medchemica::mol_from_smiles("c1ccccc1"));
    std::string ethanol_fp = medchemica::mol_morgan_fp(medchemica::mol_from_smiles("CCO"));
    double sim = medchemica::mol_morgan_tanimoto(benzene_fp, ethanol_fp);
    REQUIRE(sim < 0.3);
}
