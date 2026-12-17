# mathFISH

Web application for calculating thermodynamic parameters of FISH (Fluorescence In Situ Hybridization) probes.

## Table of Contents

- [Design](#design)
  - [Components](#components)
  - [Version choices](#version-choices)
  - [Repository layout](#repository-layout)
- [Install and Run](#install-and-run)
  - [Prerequisites](#prerequisites)
  - [Obtain the UNAFold tarball](#obtain-the-unafold-tarball)
  - [Build and run](#build-and-run)
  - [Updating an existing deployment](#updating-an-existing-deployment)
- [Configuration](#configuration)
- [Testing](#testing)
- [Troubleshooting](#troubleshooting)

## Design

mathFISH ships as a single Docker image. The image is built locally from a UNAFold tarball you supply — UNAFold's license forbids redistribution, so the tarball cannot be committed to this repository or distributed in a prebuilt image. Everything else (PHP, Apache, Python code, ClustalW, reference data) is in the image.

### Components

| Component  | Version | Source           | Purpose                                                  |
|------------|---------|------------------|----------------------------------------------------------|
| PHP        | 8.4 (≥ 8.4.29) | `php:8.4-apache-bookworm` | Web frontend                                |
| Apache     | 2.4     | `php:8.4-apache-bookworm` | Web server                                      |
| Python     | 3.11    | Debian bookworm  | Computation scripts                                      |
| numpy      | 1.24    | Debian bookworm  | Numerical computing                                      |
| matplotlib | 3.6     | Debian bookworm  | Plot generation                                          |
| ClustalW2  | 2.1     | `dependencies/`  | Pairwise sequence alignment (tarball in repo already)    |
| UNAFold    | 3.3     | user-supplied    | Nucleic acid folding (`hybrid-ss-min`, `hybrid-2s.pl`)   |

### Version choices

- **PHP 8.4, at least 8.4.29.** The image builds from `php:8.4-apache-bookworm`, which follows 8.4 patch releases. A build step fails on anything older than 8.4.29, the December 2026 security release (15 CVEs, among them the mod_php use-after-free CVE-2026-151113); 8.4.28 fixed phpAfterShell (CVE-2026-126714); 8.4.27 fixed PHP2Shell (CVE-2026-109618, CVE-2026-109619). PHP 8.4 gets security fixes until 31 Dec 2028.
- **Debian bookworm, not trixie.** Bookworm's gcc 12 compiles UNAFold 3.3's old C; trixie's gcc 14 is stricter and untested here.
- **numpy and matplotlib from Debian packages.** Bookworm's pip refuses system-wide installs.
- **Results unchanged from the PHP 7.4 / numpy 1.19 image (checked 2026-10).** All 8 CLI cases match its output ([tests/expected_cli.out](tests/expected_cli.out)): text identical, 342 of 972 numbers moved in the last digits, at most 4.2e-14 relative. CI repeats this check on every build.
- **Benchmark against the code before 2026-11-19 (checked 2026-12-08).** 190 runs covering every domain and domain boundary of the 6 references, partial sequences, wrong labels, the three ways of giving a probe site, mismatch, competitor, formamide and series. 173 give the same numbers as the old code; 17 differ because the old code gave ΔG°3 at the 5.0 kcal/mol cap, with no warning, when the probe's domain started before the submitted sequence (fixed 2026-11-19). CI compares all 190 with [tests/benchmark/expected_matrix.out](tests/benchmark/expected_matrix.out) on every build.

Re-run [tests/TESTING.md](tests/TESTING.md) in full before trusting any other version change.

### Repository layout

```
mathfish/
├── Dockerfile               # builds the runtime image (PHP/Apache + Python + ClustalW + UNAFold)
├── docker-compose.yml       # one-service compose for the runtime container
├── readme.md                # this file
├── .dockerignore, .gitignore
├── dependencies/            # build inputs
│   ├── clustalw-2.1.tar.gz  # committed (permissive license, ships in Bioconda)
│   └── unafold-3.3.tar.gz   # NOT committed (licensed); placed by user before build
├── docker/                  # PHP ini and Apache conf copied into the image
├── tests/                   # smoke tests + per-feature procedures
│   ├── TESTING.md
│   ├── run_cli_tests.sh     # runs the Python scripts directly
│   ├── run_http_tests.sh    # posts every form through Apache + PHP
│   ├── compare_cli_output.py, expected_cli.out  # CLI results vs the reference output
│   ├── benchmark/           # 190-case matrix: cases.py, run_matrix.py, compare_trees.py, expected_matrix.out
│   └── …test fixtures
└── web/                     # application code copied into the image at /var/www/html/
    ├── *.php                # frontend pages
    ├── *.py                 # computation scripts
    └── inputFiles/          # reference rRNA sequences and stacking parameters
```

## Install and Run

### Prerequisites

- Docker Engine (or Docker Desktop) with Docker Compose v2
- A copy of `unafold-3.3.tar.gz` you've obtained under your own academic license (see below)
- On Apple Silicon / other ARM hosts: Docker will emulate `linux/amd64`, slower but functional

### Obtain the UNAFold tarball

UNAFold's license does not permit redistribution, so this repository does not include it. **mathFISH was built and validated against UNAFold 3.3 source; we have not tested it against UNAFold 4.0.** You will need to obtain a copy yourself.

1. Licensing is handled by **RPI's Office of Technology Commercialization** — email **burtok2@rpi.edu** (or call 518-276-3675). RPI's project page: <https://ipo.rpi.edu/invention/unafold-version-40>.
2. Place the tarball at `./dependencies/unafold-3.3.tar.gz`. If you obtain a different 3.x point release, rename the tarball to `unafold-3.3.tar.gz` *and* arrange for the extracted directory to be named `unafold-3.3` so the Dockerfile's `COPY` / `tar -xzf` / `cd unafold-3.3` steps still work — the cleanest way is to extract, rename the directory to `unafold-3.3`, then re-tar.

The Dockerfile compiles UNAFold from this tarball at build time and bakes the resulting binaries into the image. The tarball stays out of git via `.gitignore`, so it persists across `git pull` and won't be accidentally committed.

### Build and run

```bash
git clone <this repository> mathfish
cd mathfish

# place dependencies/unafold-3.3.tar.gz here (see above)

docker compose build
docker compose up -d

# open http://localhost
```

Defaults: container name `mathfish`, host port 80.

### Updating an existing deployment

```bash
cd /path/to/mathfish
git pull
docker compose build --no-cache && docker compose up -d
```

If the tarball was lost (for example the working tree was wiped), re-stage `dependencies/unafold-3.3.tar.gz` from your secure copy before building.

## Configuration

### Ports

Default: `80:80` (host:container). Edit [docker-compose.yml](docker-compose.yml) to change:

```yaml
ports:
  - "8080:80"   # host:container
```

### Environment variables

| Variable | Default | Description |
|---|---|---|
| `TZ` | `America/Chicago` | Container timezone |

### Volume mounts (optional)

For debugging, file persistence, or live editing, uncomment the volumes block in [docker-compose.yml](docker-compose.yml):

```yaml
volumes:
  - ./userFiles:/var/www/html/userFiles
```

Create the host directory first: `mkdir -p ./userFiles && chmod 777 ./userFiles`.

### Container management

```bash
# Start / stop
docker compose up -d
docker compose down

# Logs
docker logs mathfish

# Shell into container
docker exec -it mathfish bash

# Status / health
docker compose ps
```

## Testing

See [tests/TESTING.md](tests/TESTING.md) for:

- CLI tests runnable inside the Docker container
- Web UI test procedures for all 8 analysis features
- Expected output values for validation
- A copy-pasteable General Analysis smoke test

To run all 19 CLI cases against the running container and compare them with the reference output:

```bash
docker cp tests/run_cli_tests.sh mathfish:/tmp/run_cli_tests.sh
docker exec -w /var/www/html mathfish bash /tmp/run_cli_tests.sh > tests.out
python3 tests/compare_cli_output.py tests/expected_cli.out tests.out
```

To post all 8 forms through Apache and PHP (plus three formamide row-selection checks, SYS-4247), then check the error log for PHP warnings:

```bash
docker cp tests/run_http_tests.sh mathfish:/tmp/run_http_tests.sh
docker exec mathfish bash /tmp/run_http_tests.sh
docker logs mathfish 2>&1 | grep -cE 'PHP (Parse error|Fatal error|Warning|Deprecated|Notice)'   # expect 0
```

## Troubleshooting

Container won't start:
```bash
docker logs mathfish
```

Missing UNAFold tarball at build time — `docker compose build` errors with `COPY failed`:
```bash
ls dependencies/unafold-3.3.tar.gz   # must exist before building
```

Check binaries are on PATH:
```bash
docker exec mathfish which clustalw2 hybrid-ss-min python3
```

Check `userFiles/` permissions — should show `drwxrwsr-x` (2775) owned by `www-data:www-data`:
```bash
docker exec mathfish ls -la /var/www/html/userFiles/
```

Health check failing:
```bash
docker exec mathfish curl -f http://localhost/
```
