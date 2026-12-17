# FindMySQL.cmake — locate MySQL development headers
#
# Sets:
#   MYSQL_FOUND        - TRUE if mysql.h was found
#   MYSQL_INCLUDE_DIR  - directory containing mysql.h

if(NOT MYSQL_INCLUDE_DIR)
    find_path(MYSQL_INCLUDE_DIR
        NAMES mysql.h
        PATHS
            ${CMAKE_PREFIX_PATH}/include/mysql
            /usr/include/mysql
            /usr/local/include/mysql
            /opt/homebrew/include/mysql
        NO_DEFAULT_PATH
    )
    if(NOT MYSQL_INCLUDE_DIR)
        find_path(MYSQL_INCLUDE_DIR NAMES mysql.h PATH_SUFFIXES mysql)
    endif()
endif()

include(FindPackageHandleStandardArgs)
find_package_handle_standard_args(MySQL
    REQUIRED_VARS MYSQL_INCLUDE_DIR
    FAIL_MESSAGE "Could not find MySQL headers. Set MYSQL_INCLUDE_DIR or ensure mysql-devel is installed in the active mamba environment."
)

mark_as_advanced(MYSQL_INCLUDE_DIR)
