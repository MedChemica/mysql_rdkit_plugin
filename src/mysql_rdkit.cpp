// Copyright 2026 MedChemica Limited
// SPDX-License-Identifier: GPL-2.0-or-later

#include <mysql.h>
#include <mysql/udf_registration_types.h>
#include <cstring>
#include <memory>
#include "mol_io.h"
#include <GraphMol/GraphMol.h>
#include <GraphMol/MolPickler.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <DataStructs/ExplicitBitVect.h>
#include <DataStructs/BitOps.h>

struct TanimotoCache {
    std::unique_ptr<ExplicitBitVect> query_fp;
};

struct SubstructCache {
    std::unique_ptr<RDKit::RWMol> pattern;
    std::unique_ptr<ExplicitBitVect> pattern_fp;
};

static std::unique_ptr<RDKit::RWMol> parse_pattern(const std::string& data) {
    try {
        auto mol = std::make_unique<RDKit::RWMol>();
        RDKit::MolPickler::molFromPickle(data, *mol);
        return mol;
    } catch (...) {}
    std::unique_ptr<RDKit::RWMol> mol(RDKit::SmartsToMol(data));
    return mol;
}

static constexpr unsigned long kMaxResultLength = 255;
static constexpr unsigned long kMaxReturnLength = 65535;

static char *return_string(UDF_INIT *initid, const std::string& data,
                           char *result, unsigned long *length,
                           bool *is_null, bool *error) {
    if (data.size() > kMaxReturnLength) {
        *is_null = true;
        *length = 0;
        *error = true;
        return nullptr;
    }
    *is_null = false;
    *error = false;
    *length = static_cast<unsigned long>(data.size());
    if (data.size() <= kMaxResultLength) {
        std::memcpy(result, data.data(), data.size());
        return result;
    }
    delete[] initid->ptr;
    initid->ptr = new char[data.size()];
    std::memcpy(initid->ptr, data.data(), data.size());
    return initid->ptr;
}

extern "C" {

// ============================================================
// rdkit_version() -> STRING
// ============================================================

bool rdkit_version_init(UDF_INIT *initid, UDF_ARGS *args, char *message) {
    if (args->arg_count != 0) {
        strncpy(message, "rdkit_version() takes no arguments", MYSQL_ERRMSG_SIZE);
        message[MYSQL_ERRMSG_SIZE - 1] = '\0';
        return true;
    }
    initid->maybe_null = false;
    initid->max_length = kMaxResultLength;
    return false;
}

void rdkit_version_deinit(UDF_INIT *) {}

char *rdkit_version(UDF_INIT *, UDF_ARGS *,
                    char *result, unsigned long *length,
                    bool *is_null, bool *error) {
    try {
        std::string version = medchemica::rdkit_version();
        if (version.size() >= kMaxResultLength) {
            *is_null = true;
            *length = 0;
            *error = true;
            return nullptr;
        }
        std::memcpy(result, version.c_str(), version.size());
        *length = static_cast<unsigned long>(version.size());
        *is_null = false;
        *error = false;
        return result;
    } catch (...) {
        *is_null = true;
        *length = 0;
        *error = true;
        return nullptr;
    }
}

// ============================================================
// mol_from_smiles(smiles STRING) -> STRING (binary pickle)
// ============================================================

bool mol_from_smiles_init(UDF_INIT *initid, UDF_ARGS *args, char *message) {
    if (args->arg_count != 1) {
        strncpy(message, "mol_from_smiles() requires one argument", MYSQL_ERRMSG_SIZE);
        message[MYSQL_ERRMSG_SIZE - 1] = '\0';
        return true;
    }
    args->arg_type[0] = STRING_RESULT;
    initid->maybe_null = true;
    initid->max_length = kMaxReturnLength;
    initid->ptr = nullptr;
    return false;
}

void mol_from_smiles_deinit(UDF_INIT *initid) {
    delete[] initid->ptr;
}

char *mol_from_smiles(UDF_INIT *initid, UDF_ARGS *args,
                      char *result, unsigned long *length,
                      bool *is_null, bool *error) {
    try {
        if (!args->args[0]) {
            *is_null = true;
            *length = 0;
            *error = false;
            return nullptr;
        }
        std::string smiles(args->args[0], args->lengths[0]);
        std::string pickle = medchemica::mol_from_smiles(smiles);
        return return_string(initid, pickle, result, length, is_null, error);
    } catch (...) {
        *is_null = true;
        *length = 0;
        *error = false;
        return nullptr;
    }
}

// ============================================================
// mol_from_molblock(ctab STRING) -> STRING (binary pickle)
// ============================================================

bool mol_from_molblock_init(UDF_INIT *initid, UDF_ARGS *args, char *message) {
    if (args->arg_count != 1) {
        strncpy(message, "mol_from_molblock() requires one argument", MYSQL_ERRMSG_SIZE);
        message[MYSQL_ERRMSG_SIZE - 1] = '\0';
        return true;
    }
    args->arg_type[0] = STRING_RESULT;
    initid->maybe_null = true;
    initid->max_length = kMaxReturnLength;
    initid->ptr = nullptr;
    return false;
}

void mol_from_molblock_deinit(UDF_INIT *initid) {
    delete[] initid->ptr;
}

char *mol_from_molblock(UDF_INIT *initid, UDF_ARGS *args,
                    char *result, unsigned long *length,
                    bool *is_null, bool *error) {
    try {
        if (!args->args[0]) {
            *is_null = true;
            *length = 0;
            *error = false;
            return nullptr;
        }
        std::string ctab(args->args[0], args->lengths[0]);
        std::string pickle = medchemica::mol_from_molblock(ctab);
        return return_string(initid, pickle, result, length, is_null, error);
    } catch (...) {
        *is_null = true;
        *length = 0;
        *error = false;
        return nullptr;
    }
}

// ============================================================
// mol_to_smiles(mol STRING) -> STRING
// ============================================================

bool mol_to_smiles_init(UDF_INIT *initid, UDF_ARGS *args, char *message) {
    if (args->arg_count != 1) {
        strncpy(message, "mol_to_smiles() requires one argument", MYSQL_ERRMSG_SIZE);
        message[MYSQL_ERRMSG_SIZE - 1] = '\0';
        return true;
    }
    args->arg_type[0] = STRING_RESULT;
    initid->maybe_null = true;
    initid->max_length = kMaxReturnLength;
    initid->ptr = nullptr;
    return false;
}

void mol_to_smiles_deinit(UDF_INIT *initid) {
    delete[] initid->ptr;
}

char *mol_to_smiles(UDF_INIT *initid, UDF_ARGS *args,
                    char *result, unsigned long *length,
                    bool *is_null, bool *error) {
    try {
        if (!args->args[0]) {
            *is_null = true;
            *length = 0;
            *error = false;
            return nullptr;
        }
        std::string pickle(args->args[0], args->lengths[0]);
        std::string smiles = medchemica::mol_to_smiles(pickle);
        return return_string(initid, smiles, result, length, is_null, error);
    } catch (...) {
        *is_null = true;
        *length = 0;
        *error = false;
        return nullptr;
    }
}

// ============================================================
// mol_to_smarts(mol STRING) -> STRING
// ============================================================

bool mol_to_smarts_init(UDF_INIT *initid, UDF_ARGS *args, char *message) {
    if (args->arg_count != 1) {
        strncpy(message, "mol_to_smarts() requires one argument", MYSQL_ERRMSG_SIZE);
        message[MYSQL_ERRMSG_SIZE - 1] = '\0';
        return true;
    }
    args->arg_type[0] = STRING_RESULT;
    initid->maybe_null = true;
    initid->max_length = kMaxReturnLength;
    initid->ptr = nullptr;
    return false;
}

void mol_to_smarts_deinit(UDF_INIT *initid) {
    delete[] initid->ptr;
}

char *mol_to_smarts(UDF_INIT *initid, UDF_ARGS *args,
                    char *result, unsigned long *length,
                    bool *is_null, bool *error) {
    try {
        if (!args->args[0]) {
            *is_null = true;
            *length = 0;
            *error = false;
            return nullptr;
        }
        std::string pickle(args->args[0], args->lengths[0]);
        std::string smarts = medchemica::mol_to_smarts(pickle);
        return return_string(initid, smarts, result, length, is_null, error);
    } catch (...) {
        *is_null = true;
        *length = 0;
        *error = false;
        return nullptr;
    }
}

// ============================================================
// mol_is_valid(smiles STRING) -> INTEGER
// ============================================================

bool mol_is_valid_init(UDF_INIT *initid, UDF_ARGS *args, char *message) {
    if (args->arg_count != 1) {
        strncpy(message, "mol_is_valid() requires one argument", MYSQL_ERRMSG_SIZE);
        message[MYSQL_ERRMSG_SIZE - 1] = '\0';
        return true;
    }
    args->arg_type[0] = STRING_RESULT;
    initid->maybe_null = true;
    return false;
}

void mol_is_valid_deinit(UDF_INIT *) {}

long long mol_is_valid(UDF_INIT *, UDF_ARGS *args,
                       bool *is_null, bool *error) {
    try {
        if (!args->args[0]) {
            *is_null = true;
            *error = false;
            return 0;
        }
        std::string smiles(args->args[0], args->lengths[0]);
        *is_null = false;
        *error = false;
        return medchemica::mol_is_valid(smiles) ? 1 : 0;
    } catch (...) {
        *is_null = true;
        *error = true;
        return 0;
    }
}

// ============================================================
// mol_from_smarts(smarts STRING) -> STRING (binary pickle)
// ============================================================

bool mol_from_smarts_init(UDF_INIT *initid, UDF_ARGS *args, char *message) {
    if (args->arg_count != 1) {
        strncpy(message, "mol_from_smarts() requires one argument", MYSQL_ERRMSG_SIZE);
        message[MYSQL_ERRMSG_SIZE - 1] = '\0';
        return true;
    }
    args->arg_type[0] = STRING_RESULT;
    initid->maybe_null = true;
    initid->max_length = kMaxReturnLength;
    initid->ptr = nullptr;
    return false;
}

void mol_from_smarts_deinit(UDF_INIT *initid) {
    delete[] initid->ptr;
}

char *mol_from_smarts(UDF_INIT *initid, UDF_ARGS *args,
                      char *result, unsigned long *length,
                      bool *is_null, bool *error) {
    try {
        if (!args->args[0]) {
            *is_null = true;
            *length = 0;
            *error = false;
            return nullptr;
        }
        std::string smarts(args->args[0], args->lengths[0]);
        std::string pickle = medchemica::mol_from_smarts(smarts);
        return return_string(initid, pickle, result, length, is_null, error);
    } catch (...) {
        *is_null = true;
        *length = 0;
        *error = false;
        return nullptr;
    }
}

// ============================================================
// mol_substruct_fp(mol STRING) -> STRING (serialised fingerprint)
// ============================================================

bool mol_substruct_fp_init(UDF_INIT *initid, UDF_ARGS *args, char *message) {
    if (args->arg_count != 1) {
        strncpy(message, "mol_substruct_fp() requires one argument", MYSQL_ERRMSG_SIZE);
        message[MYSQL_ERRMSG_SIZE - 1] = '\0';
        return true;
    }
    args->arg_type[0] = STRING_RESULT;
    initid->maybe_null = true;
    initid->max_length = kMaxReturnLength;
    initid->ptr = nullptr;
    return false;
}

void mol_substruct_fp_deinit(UDF_INIT *initid) {
    delete[] initid->ptr;
}

char *mol_substruct_fp(UDF_INIT *initid, UDF_ARGS *args,
                       char *result, unsigned long *length,
                       bool *is_null, bool *error) {
    try {
        if (!args->args[0]) {
            *is_null = true;
            *length = 0;
            *error = false;
            return nullptr;
        }
        std::string mol_pickle(args->args[0], args->lengths[0]);
        std::string fp = medchemica::mol_substruct_fp(mol_pickle);
        return return_string(initid, fp, result, length, is_null, error);
    } catch (...) {
        *is_null = true;
        *length = 0;
        *error = false;
        return nullptr;
    }
}

// ============================================================
// mol_fp_contains(mol_fp, pattern_fp) -> INTEGER
// ============================================================

bool mol_fp_contains_init(UDF_INIT *initid, UDF_ARGS *args, char *message) {
    if (args->arg_count != 2) {
        strncpy(message, "mol_fp_contains() requires two arguments", MYSQL_ERRMSG_SIZE);
        message[MYSQL_ERRMSG_SIZE - 1] = '\0';
        return true;
    }
    args->arg_type[0] = STRING_RESULT;
    args->arg_type[1] = STRING_RESULT;
    initid->maybe_null = true;
    return false;
}

void mol_fp_contains_deinit(UDF_INIT *) {}

long long mol_fp_contains(UDF_INIT *, UDF_ARGS *args,
                          bool *is_null, bool *error) {
    try {
        if (!args->args[0] || !args->args[1]) {
            *is_null = true;
            *error = false;
            return 0;
        }
        std::string mol_fp(args->args[0], args->lengths[0]);
        std::string pattern_fp(args->args[1], args->lengths[1]);
        *is_null = false;
        *error = false;
        return medchemica::mol_fp_contains(mol_fp, pattern_fp) ? 1 : 0;
    } catch (...) {
        *is_null = true;
        *error = false;
        return 0;
    }
}

// ============================================================
// mol_substruct(mol, pattern) -> INTEGER              (2 args)
// mol_substruct(mol, mol_fp, pattern)                 (3 args)
// ============================================================

static bool substruct_init_common(UDF_INIT *initid, UDF_ARGS *args,
                                  char *message, const char *name) {
    if (args->arg_count != 2 && args->arg_count != 3) {
        snprintf(message, MYSQL_ERRMSG_SIZE, "%s() requires 2 or 3 arguments", name);
        message[MYSQL_ERRMSG_SIZE - 1] = '\0';
        return true;
    }
    for (unsigned int i = 0; i < args->arg_count; ++i)
        args->arg_type[i] = STRING_RESULT;
    initid->maybe_null = true;
    initid->ptr = nullptr;

    int pattern_idx = (args->arg_count == 3) ? 2 : 1;

    auto *cache = new SubstructCache();
    if (args->args[pattern_idx]) {
        try {
            std::string data(args->args[pattern_idx], args->lengths[pattern_idx]);
            cache->pattern = parse_pattern(data);
            if (cache->pattern && args->arg_count == 3) {
                std::string fp_data = medchemica::mol_substruct_fp(*cache->pattern);
                cache->pattern_fp = std::make_unique<ExplicitBitVect>(fp_data);
            }
        } catch (...) {
        }
    }
    initid->ptr = reinterpret_cast<char *>(cache);
    return false;
}

static void substruct_deinit_common(UDF_INIT *initid) {
    delete reinterpret_cast<SubstructCache *>(initid->ptr);
}

bool mol_substruct_init(UDF_INIT *initid, UDF_ARGS *args, char *message) {
    return substruct_init_common(initid, args, message, "mol_substruct");
}

void mol_substruct_deinit(UDF_INIT *initid) {
    substruct_deinit_common(initid);
}

long long mol_substruct(UDF_INIT *initid, UDF_ARGS *args,
                        bool *is_null, bool *error) {
    try {
        int pat_idx = (args->arg_count == 3) ? 2 : 1;
        if (!args->args[0] || !args->args[pat_idx]) {
            *is_null = true;
            *error = false;
            return 0;
        }
        auto *cache = reinterpret_cast<SubstructCache *>(initid->ptr);

        if (args->arg_count == 3 && args->args[1] && cache->pattern_fp) {
            std::string mol_fp(args->args[1], args->lengths[1]);
            ExplicitBitVect mol_bv(mol_fp);
            if (!AllProbeBitsMatch(*cache->pattern_fp, mol_bv)) {
                *is_null = false;
                *error = false;
                return 0;
            }
        }

        std::string mol_pickle(args->args[0], args->lengths[0]);
        *is_null = false;
        *error = false;
        if (cache->pattern)
            return medchemica::mol_substruct(mol_pickle, *cache->pattern) ? 1 : 0;
        std::string pat_data(args->args[pat_idx], args->lengths[pat_idx]);
        auto pattern = parse_pattern(pat_data);
        if (!pattern) { *is_null = true; return 0; }
        return medchemica::mol_substruct(mol_pickle, *pattern) ? 1 : 0;
    } catch (...) {
        *is_null = true;
        *error = false;
        return 0;
    }
}

// ============================================================
// mol_substruct_count(mol, pattern) -> INTEGER              (2 args)
// mol_substruct_count(mol, mol_fp, pattern)                 (3 args)
// ============================================================

bool mol_substruct_count_init(UDF_INIT *initid, UDF_ARGS *args, char *message) {
    return substruct_init_common(initid, args, message, "mol_substruct_count");
}

void mol_substruct_count_deinit(UDF_INIT *initid) {
    substruct_deinit_common(initid);
}

long long mol_substruct_count(UDF_INIT *initid, UDF_ARGS *args,
                              bool *is_null, bool *error) {
    try {
        int pat_idx = (args->arg_count == 3) ? 2 : 1;
        if (!args->args[0] || !args->args[pat_idx]) {
            *is_null = true;
            *error = false;
            return 0;
        }
        auto *cache = reinterpret_cast<SubstructCache *>(initid->ptr);

        if (args->arg_count == 3 && args->args[1] && cache->pattern_fp) {
            std::string mol_fp(args->args[1], args->lengths[1]);
            ExplicitBitVect mol_bv(mol_fp);
            if (!AllProbeBitsMatch(*cache->pattern_fp, mol_bv)) {
                *is_null = false;
                *error = false;
                return 0;
            }
        }

        std::string mol_pickle(args->args[0], args->lengths[0]);
        *is_null = false;
        *error = false;
        if (cache->pattern) {
            return medchemica::mol_substruct_count(mol_pickle, *cache->pattern);
        }
        std::string pat_data(args->args[pat_idx], args->lengths[pat_idx]);
        auto pattern = parse_pattern(pat_data);
        if (!pattern) { *is_null = true; return 0; }
        return medchemica::mol_substruct_count(mol_pickle, *pattern);
    } catch (...) {
        *is_null = true;
        *error = false;
        return 0;
    }
}

// ============================================================
// mol_morgan_fp(mol STRING) -> STRING (serialised fingerprint)
// ============================================================

bool mol_morgan_fp_init(UDF_INIT *initid, UDF_ARGS *args, char *message) {
    if (args->arg_count != 1) {
        strncpy(message, "mol_morgan_fp() requires one argument", MYSQL_ERRMSG_SIZE);
        message[MYSQL_ERRMSG_SIZE - 1] = '\0';
        return true;
    }
    args->arg_type[0] = STRING_RESULT;
    initid->maybe_null = true;
    initid->max_length = kMaxReturnLength;
    initid->ptr = nullptr;
    return false;
}

void mol_morgan_fp_deinit(UDF_INIT *initid) {
    delete[] initid->ptr;
}

char *mol_morgan_fp(UDF_INIT *initid, UDF_ARGS *args,
                    char *result, unsigned long *length,
                    bool *is_null, bool *error) {
    try {
        if (!args->args[0]) {
            *is_null = true;
            *length = 0;
            *error = false;
            return nullptr;
        }
        std::string mol_pickle(args->args[0], args->lengths[0]);
        std::string fp = medchemica::mol_morgan_fp(mol_pickle);
        return return_string(initid, fp, result, length, is_null, error);
    } catch (...) {
        *is_null = true;
        *length = 0;
        *error = false;
        return nullptr;
    }
}

// ============================================================
// mol_morgan_tanimoto(morgan_fp STRING, query STRING) -> REAL
// query can be a serialised fingerprint or a SMILES string
// ============================================================

static std::unique_ptr<ExplicitBitVect> parse_morgan_fp(const std::string& data) {
    try {
        return std::make_unique<ExplicitBitVect>(data);
    } catch (...) {}
    std::string pickle = medchemica::mol_from_smiles(data);
    std::string fp = medchemica::mol_morgan_fp(pickle);
    return std::make_unique<ExplicitBitVect>(fp);
}

bool mol_morgan_tanimoto_init(UDF_INIT *initid, UDF_ARGS *args, char *message) {
    if (args->arg_count != 2) {
        strncpy(message, "mol_morgan_tanimoto() requires two arguments", MYSQL_ERRMSG_SIZE);
        message[MYSQL_ERRMSG_SIZE - 1] = '\0';
        return true;
    }
    args->arg_type[0] = STRING_RESULT;
    args->arg_type[1] = STRING_RESULT;
    initid->maybe_null = true;
    initid->decimals = 31;

    auto *cache = new(std::nothrow) TanimotoCache;
    if (!cache) {
        strncpy(message, "mol_morgan_tanimoto() allocation failed", MYSQL_ERRMSG_SIZE);
        message[MYSQL_ERRMSG_SIZE - 1] = '\0';
        return true;
    }

    if (args->args[1]) {
        try {
            std::string data(args->args[1], args->lengths[1]);
            cache->query_fp = parse_morgan_fp(data);
        } catch (...) {
            delete cache;
            strncpy(message, "mol_morgan_tanimoto() invalid query fingerprint or SMILES", MYSQL_ERRMSG_SIZE);
            message[MYSQL_ERRMSG_SIZE - 1] = '\0';
            return true;
        }
    }

    initid->ptr = reinterpret_cast<char *>(cache);
    return false;
}

void mol_morgan_tanimoto_deinit(UDF_INIT *initid) {
    delete reinterpret_cast<TanimotoCache *>(initid->ptr);
}

double mol_morgan_tanimoto(UDF_INIT *initid, UDF_ARGS *args,
                    bool *is_null, bool *error) {
    try {
        if (!args->args[0] || !args->args[1]) {
            *is_null = true;
            *error = false;
            return 0.0;
        }
        auto *cache = reinterpret_cast<TanimotoCache *>(initid->ptr);
        std::string fp1_data(args->args[0], args->lengths[0]);
        ExplicitBitVect bv1(fp1_data);

        *is_null = false;
        *error = false;
        if (cache->query_fp) {
            return TanimotoSimilarity(bv1, *cache->query_fp);
        }
        std::string data(args->args[1], args->lengths[1]);
        auto bv2 = parse_morgan_fp(data);
        return TanimotoSimilarity(bv1, *bv2);
    } catch (...) {
        *is_null = true;
        *error = false;
        return 0.0;
    }
}

}
