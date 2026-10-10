# development in intellij idea

splice2protein remains a standard maven java project and can be opened directly from `pom.xml`.

## recommended sdk

use jdk 17 or newer.

in intellij idea:

```text
file -> project structure -> project -> sdk -> java 17+
```

## full build workflow

after code changes, use the complete project build rather than compiling one java file in isolation:

```bash
mvn clean package
```

then run the synthetic regression suite:

```bash
./smoke_test.sh
```

if maven is unavailable, the portable full-source build is:

```bash
./build.sh
./smoke_test.sh
```

both compile all files under `src/main/java`. `build.sh` also packages resources under `src/main/resources`, including the bundled plotting script.

## key directories

```text
src/main/java/org/splice2protein/
src/main/resources/scripts/
scripts/
docs/
examples/
```

## runtime design

the core jar has no third-party java runtime dependency. optional plotting is delegated to r. alphafold is treated as an external structure-prediction engine; splice2protein only prepares inputs and imports confidence summaries.
