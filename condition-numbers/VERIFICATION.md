# Replaying the condition-number results

Run the following from `condition-numbers/` with Python assertions enabled. The order-18 registration check used Python 3.12.14, Apple clang 21.0.0 (arm64), and nauty 2.9.1. The lower-bound census requires a C++17 compiler with 128-bit integer support. The classification requires C++17 and writes its intermediate lists in temporary storage.

```sh
sh condition18/replay.sh /path/to/nauty2_9_1/geng
sh condition18/classification/replay.sh
python3 -B condition18/affine_witness.py
```

The first search enumerates parity blocks and tests all permitted block splits. Its output ends with squared lower bound 2 and a sign witness attaining 2. The second starts from the equality Gram type, generates 3,168 admissible binary blocks, joins these to give 5,971,968 normalized realizations, and checks both orbits and their representatives against the saved output. The affine construction checks the attaining spectrum directly. These are complementary checks; the orbit enumeration uses the Gram classification from the first search. [Lower-bound output](condition18/replay-counts.txt) · [Classification output](condition18/classification/expected.txt)

The following commands test the other stored witnesses.

```sh
python3 -B condition26/check.py
python3 -B condition50/check.py
python3 -B condition-paley/verify.py
python3 -B condition-paley/powers.py --verify
python3 -B condition-groups/verify.py
```

For the smaller orders, the [replay checklist](condition-replay-7-15.md) distinguishes complete graph generation from checks on stored survivors. For order 15, pass a configured, writable nauty 2.9.1 source directory to `bash condition15/run.sh` to regenerate the candidates. The [order-nine verification notes](condition9/README.md) give a second exhaustive route using unlabelled graphs.

## External input

nauty 2.9.1 is distributed separately. Its source and SHA-256 are pinned in [the build notes](condition15/nauty-source.txt). The order-11 filtered graph6 list has its generation command and checksum in [the order-11 proof](condition10/order11-proof.md).
