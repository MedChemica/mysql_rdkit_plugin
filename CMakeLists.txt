# Copyright 2026 MedChemica Limited
# SPDX-License-Identifier: GPL-2.0-or-later

cmake_minimum_required(VERSION 3.14)
cmake_policy(SET CMP0167 NEW)
project(MySQLRDKit LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)

list(APPEND CMAKE_MODULE_PATH ${CMAKE_CURRENT_SOURCE_DIR}/cmake)

# --- Dependencies ---

# RDKit from mamba environment
find_package(rdkit REQUIRED)

# MySQL headers
find_package(MySQL REQUIRED)

# RPATH for development: find RDKit .so/.dylib at runtime
set(CMAKE_BUILD_RPATH "$ENV{CONDA_PREFIX}/lib")

# --- Plugin shared library ---

add_library(mysql_rdkit SHARED
    src/mol_io.cpp
    src/mysql_rdkit.cpp
)

target_include_directories(mysql_rdkit PRIVATE
    ${MYSQL_INCLUDE_DIR}
    ${RDKit_INCLUDE_DIRS}
)

target_link_libraries(mysql_rdkit PRIVATE
    RDKit::RDGeneral
    RDKit::GraphMol
    RDKit::SmilesParse
    RDKit::FileParsers
    RDKit::SubstructMatch
    RDKit::Fingerprints
    RDKit::DataStructs
)

# No 'lib' prefix — MySQL expects 'mysql_rdkit.so', not 'libmysql_rdkit.so'
set_target_properties(mysql_rdkit PROPERTIES PREFIX "")

# --- Platform-specific SQL install script ---

if(APPLE)
    set(MYSQL_RDKIT_SONAME "mysql_rdkit.dylib")
else()
    set(MYSQL_RDKIT_SONAME "mysql_rdkit.so")
endif()

configure_file(
    ${CMAKE_CURRENT_SOURCE_DIR}/sql/install.sql.in
    ${CMAKE_CURRENT_BINARY_DIR}/sql/install.sql
    @ONLY
)

file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/sql/uninstall.sql
     DESTINATION ${CMAKE_CURRENT_BINARY_DIR}/sql
)

# --- Tests ---

enable_testing()
add_subdirectory(test)
