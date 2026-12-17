include(FetchContent)
FetchContent_Declare(
    Catch2
    GIT_REPOSITORY https://github.com/catchorg/Catch2.git
    GIT_TAG v3.7.1
)
FetchContent_MakeAvailable(Catch2)

add_executable(test_mol_io test_mol_io.cpp)

target_include_directories(test_mol_io PRIVATE
    ${CMAKE_SOURCE_DIR}/src
)

target_link_libraries(test_mol_io PRIVATE
    Catch2::Catch2WithMain
    RDKit::RDGeneral
    RDKit::GraphMol
    RDKit::SmilesParse
    RDKit::FileParsers
    RDKit::SubstructMatch
    RDKit::Fingerprints
    RDKit::DataStructs
)

target_sources(test_mol_io PRIVATE
    ${CMAKE_SOURCE_DIR}/src/mol_io.cpp
)

list(APPEND CMAKE_MODULE_PATH ${catch2_SOURCE_DIR}/extras)
include(Catch)
catch_discover_tests(test_mol_io)
