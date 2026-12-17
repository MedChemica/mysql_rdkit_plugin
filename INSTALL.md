# Installing mysql_rdkit

## Prerequisites

- MySQL 8.x with development headers (`mysql_config --include` works)
- RDKit mamba/conda environment with cmake
- C++20 compiler (gcc 10+ or clang 12+)

## Build
Mamba env created with:
```bash
mamba create -n RDKit.2026.09.1.Dev librdkit-dev mysql-devel \
    mysql-server compilers cmake libboost-devel
```

It is probably a good idea if the rdkit version is the same as the one
being used in production, and the MySQL version should probably match
or at least be similar.  Having said that, it has been built and
tested it on a Ubuntu box with the client at version 8.4.11 and the
server at 9.7.1 and whatever libraries mamba pulled in and it's been fine.

Note that in the commands below mamba and conda are interchangeable,
apart from `$CONDA_PREFIX`; there is no equivalent `$MAMBA_PREFIX`.

```bash
mamba activate RDKit.2026.09.1.Dev
cd MySQLPlugin
mkdir build && cd build
cmake -DMYSQL_INCLUDE_DIR=$CONDA_PREFIX/include/mysql ..
cmake --build .
ctest --output-on-failure
```

This produces `mysql_rdkit.so` (Linux) or `mysql_rdkit.dylib` (macOS)
in the build directory along with install.sql and uninstall.sql in
build/sql.

## Install the plugin

```bash
# Find MySQL's plugin directory
mysql -u root -p -e "SHOW VARIABLES LIKE 'plugin_dir';"

# Copy the shared library there (use .dylib on macOS, .so on Linux)
sudo cp mysql_rdkit.dylib /path/to/mysql/plugin_dir/  # macOS
sudo cp mysql_rdkit.so /path/to/mysql/plugin_dir/     # Linux

# Register the UDFs
mysql -u root -p < sql/install.sql
```

## macOS (Homebrew MySQL)

The build bakes the mamba environment's `lib/` directory into the
plugin as an RPATH. Since Homebrew's MySQL runs as your own user,
it can read the mamba environment directly — no library copying is
needed.

Verify the RPATH points to your mamba environment:

```bash
otool -l /path/to/mysql/plugin_dir/mysql_rdkit.dylib | grep -A2 LC_RPATH
```

If you rebuilt in a different mamba environment from the one shown,
update the RPATH:

```bash
install_name_tool -delete_rpath /old/mamba/env/lib \
    -add_rpath /new/mamba/env/lib \
    /path/to/mysql/plugin_dir/mysql_rdkit.dylib
```

Verify all dependencies resolve:

```bash
otool -L /path/to/mysql/plugin_dir/mysql_rdkit.dylib
```

Add `skip-binary-as-hex` to `~/.my.cnf`:

```ini
[client]
skip-binary-as-hex
```

Restart MySQL:

```bash
brew services restart mysql
```

## Linux (apt-installed MySQL)

MySQL must find the RDKit, Boost, and libstdc++ shared libraries at
runtime. The mamba environment's `lib/` directory contains all of
these, but the `mysql` system user typically cannot access a home
directory path like `/home/user/miniforge3/...`.

### Recommended: copy libraries to /opt/rdkit/lib

Copy the required shared libraries to a system-accessible directory
and patch RPATH so the dynamic linker finds them:

```bash
sudo mkdir -p /opt/rdkit/lib

sudo cp $CONDA_PREFIX/lib/libRDKit*.so* /opt/rdkit/lib/
sudo cp $CONDA_PREFIX/lib/libboost*.so* /opt/rdkit/lib/
sudo cp $CONDA_PREFIX/lib/libstdc++.so* /opt/rdkit/lib/
sudo cp $CONDA_PREFIX/lib/libicu*.so* /opt/rdkit/lib/

# Patch RPATH on the plugin and all copied libraries
sudo apt install patchelf
sudo patchelf --set-rpath /opt/rdkit/lib /path/to/mysql/plugin_dir/mysql_rdkit.so
for f in /opt/rdkit/lib/lib*.so*; do
  sudo patchelf --set-rpath /opt/rdkit/lib "$f" 2>/dev/null
done
sudo ldconfig
```

### LD_PRELOAD for libstdc++

The plugin is built with the mamba-supplied compiler, which uses a
newer libstdc++ than the system one. MySQL preloads the system
libstdc++ into its process before loading the plugin, and RPATH
cannot override an already-loaded library. To fix this, configure
MySQL to preload the mamba libstdc++:

```bash
sudo systemctl edit mysql   # or mysqld
```

Add:

```ini
[Service]
Environment=LD_PRELOAD=/opt/rdkit/lib/libstdc++.so.6
```

Then restart:

```bash
sudo systemctl daemon-reload
sudo systemctl restart mysql
```

**Do not** copy the mamba libstdc++ over the system one in
`/lib/x86_64-linux-gnu/` — this will crash running programs.

**Do not** add the mamba env's `lib/` directory to
`/etc/ld.so.conf.d/` — this makes mamba's libstdc++ and other
libraries visible system-wide, which can break the desktop and
other applications.

### AppArmor

On Ubuntu, AppArmor restricts which paths MySQL can access. Allow
MySQL to read from `/opt/rdkit/lib/`:

```bash
echo "/opt/rdkit/lib/** mr," | sudo tee -a /etc/apparmor.d/local/usr.sbin.mysqld
sudo apparmor_parser -r /etc/apparmor.d/usr.sbin.mysqld
sudo systemctl restart mysql
```

### Verify the mysql user can resolve all dependencies

```bash
sudo -u mysql ldd /path/to/mysql/plugin_dir/mysql_rdkit.so
```

Every library should show a resolved path. If any show "not found",
copy the missing library to `/opt/rdkit/lib/`, patch its RPATH, and
rebuild the linker cache:

```bash
sudo cp $CONDA_PREFIX/lib/libmissing*.so* /opt/rdkit/lib/
for f in /opt/rdkit/lib/libmissing*.so*; do
  sudo patchelf --set-rpath /opt/rdkit/lib "$f" 2>/dev/null
done
sudo ldconfig
```

Then re-run the `ldd` check until everything resolves.


## Verify

```sql
SELECT rdkit_version();
SELECT mol_to_smiles(mol_from_smiles('c1ccccc1'));
SELECT mol_substruct(mol_from_smiles('Cc1ccccc1'),
                     mol_from_smarts('[cR1]1[cR1][cR1][cR1][cR1][cR1]1'));
```


## String output

Things like the rdkit_version() and mol_to_smiles() functions return binary
strings which by default MySQL 8.x displays as hex.  This can be solved at
runtime by doing something like:
```sql
SELECT CAST(rdkit_version() as CHAR);
```
or by running mysql with the flag `--skip-binary-as-hex` or adding
it to the MySQL client configuration (see the macOS section above
for `~/.my.cnf`, or on Linux):

```bash
sudo vim /etc/mysql/conf.d/mysql.cnf
```

```ini
[client]
skip-binary-as-hex
```

This takes effect for new client connections without a server restart.

## Uninstall

From the build directory:


```bash
mysql -u root -p < sql/uninstall.sql
sudo rm /path/to/mysql/plugin_dir/mysql_rdkit.so
```

## Building a database

The table with the molecules in needs a molecule BLOB and a
pattern fingerprint BLOB.  Both of these are created from the SMILES.
Claude gave a spell for this:
Given a table created with:

```sql
CREATE TABLE molecules (
    smiles   VARCHAR(2000) NOT NULL,
    mol      BLOB NOT NULL DEFAULT (''),
    mol_fp   BLOB NOT NULL DEFAULT ('')
    morgan_fp    BLOB NOT NULL DEFAULT (''),
    id       INT AUTO_INCREMENT PRIMARY KEY,
);
```

make a trigger:
```sql
DELIMITER //
CREATE TRIGGER molecules_before_insert
BEFORE INSERT ON molecules
FOR EACH ROW
BEGIN
    SET NEW.mol    = mol_from_smiles(NEW.smiles);
    SET NEW.mol_fp = mol_substruct_fp(NEW.mol);
    SET NEW.morgan_fp = mol_morgan_fp(NEW.mol);
END //
DELIMITER ;
```

then you can do

```sql
insert into molecules (smiles) values ('CCO'), ('c1ccccc1'), ('Cc1ccccc1'), ('Oc1ccccc1O');
```

and the BLOBs are created for you.  This set of commands will also
build a Morgan fingerprint for each molecule, as described below.

Syntax for querying is

```sql
SELECT smiles FROM molecules WHERE mol_substruct(mol, mol_fp, mol_from_smarts('c'));
```

which does a basic substructure search or

```sql
SELECT smiles FROM molecules WHERE mol_substruct_count(mol, mol_fp, mol_from_smarts('[OH]')) > 1;
```

which allows specification of the number of times the substructure
must match in a molecule for it to be a hit.  You can also supply the SMARTS directly:

```sql
SELECT smiles FROM molecules WHERE mol_substruct(mol, mol_fp, 'c');
```

## Tanimoto Similarity Searching

Similarity searching is possible using the RDKit's Morgan fingerprint
created with default parameters.  Other fingerprints could also be
used but the necessary functions would have to be compiled into the
plugin.  The fingerprints should be built as a column in the table in
a similar manner to the substructure fingerprints, as is done with the
commands above.  Query by similarity is then done using the
mol_morgan_tanimoto function, as in this example which looks for
compounds similar to osimertinib:
```sql
SELECT smiles,
       mol_morgan_tanimoto(morgan_fp, mol_morgan_fp(mol_from_smiles('CN1C=C(C2=CC=CC=C21)C3=NC(=NC=C3)NC4=C(C=C(C(=C4)NC(=O)C=C)N(C)CCN(C)C)O'))) AS sim
FROM molecules
WHERE mol_morgan_tanimoto(morgan_fp, mol_morgan_fp(mol_from_smiles('CN1C=C(C2=CC=CC=C21)C3=NC(=NC=C3)NC4=C(C=C(C(=C4)NC(=O)C=C)N(C)CCN(C)C)O'))) >= 0.7
ORDER BY sim DESC;
```