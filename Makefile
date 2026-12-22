.DEFAULT_GOAL := check

WORKSPACE_FLAGS := --locked --workspace --all-features

# Every warning blocks, whatever the caller exported. `.cargo/config.toml` says the same for a
# cargo command typed by hand.
export CARGO_BUILD_WARNINGS := deny

# Local builds use these defaults only with sccache.
# Keep explicit settings, even empty ones. CI is unchanged.
ifeq ($(origin CI),undefined)
ifeq ($(lastword $(shell sccache --version 2>&1 && echo yes || echo no)),yes)
export RUSTC_WRAPPER ?= sccache
ifeq ($(OS),Windows_NT)
export CARGO_TARGET_X86_64_PC_WINDOWS_MSVC_LINKER ?= rust-lld.exe
endif
endif
endif

# `python3` opens the Microsoft Store on Windows.
ifeq ($(OS),Windows_NT)
PYTHON ?= python
else
PYTHON ?= python3
endif
PR_BASE ?= origin/main
PR_HEAD ?= HEAD

# In CI a job of its own runs `make deny`, and the other jobs have neither cargo-deny nor typos.
ifeq ($(origin CI),undefined)
LOCAL_CHECKS := deny-local typos
# The checkouts of CI do not hold the history that this one compares.
BRANCH_CHECKS := weakened-tests
endif

# The same checks on Windows, macOS and Linux. `cargo` takes the Rust version of
# rust-toolchain.toml, and rustup installs it at the first call.
.PHONY: check
check: tidy $(BRANCH_CHECKS) clippy test doc

# The checks that compile nothing. The pre-push hook runs them too.
.PHONY: tidy
tidy: arch doc-links script-tests $(LOCAL_CHECKS) fmt

# Layers, module order, sizes, import order and lints. Every limit is a hard limit.
.PHONY: arch
arch:
	@"$(PYTHON)" -B scripts/check_architecture.py

# The Python tests of the scripts. The output is shown only when a test fails.
# test-prove-regression.py is left to `script-tests-all`: it takes about ten seconds.
SLOW_SCRIPT_TESTS := scripts/test-prove-regression.py
.PHONY: script-tests
script-tests:
	@for test in $(filter-out $(SLOW_SCRIPT_TESTS),$(wildcard scripts/test-*.py)); do \
		output=$$("$(PYTHON)" -B "$$test" 2>&1) || { printf '%s\n' "$$output" "$$test failed." >&2; exit 1; }; \
	done
	@echo "Script tests: passed."

# Every test of the scripts, as CI runs them. On Windows, use Git Bash.
.PHONY: script-tests-all
script-tests-all:
	@failed=; for test in $(wildcard scripts/test-*); do \
		echo "== $$test"; \
		case "$$test" in *.py) "$(PYTHON)" -B "$$test" ;; *) bash "$$test" ;; esac || failed="$$failed $$test"; \
	done; \
	if [ -n "$$failed" ]; then echo "Failed:$$failed" >&2; exit 1; fi

# The links of the Markdown pages, and the crates named in ARCHITECTURE.md.
.PHONY: doc-links
doc-links:
	@"$(PYTHON)" -B scripts/check_docs.py

# The spelling of the English text. _typos.toml holds the words that are right.
.PHONY: typos
typos:
	@typos --version >/dev/null 2>&1 || { \
		echo "typos is missing: run 'cargo install typos-cli --version 1.53.0 --locked'." >&2; \
		exit 1; \
	}
	typos --format brief

.PHONY: fmt
fmt:
	cargo fmt --all -- --check

# `--keep-going` lists the warnings of every crate in one run, instead of stopping at the first.
.PHONY: clippy
clippy:
	cargo clippy $(WORKSPACE_FLAGS) --keep-going --all-targets

.PHONY: test
test:
	cargo test $(WORKSPACE_FLAGS)

.PHONY: doc
doc:
	cargo doc $(WORKSPACE_FLAGS) --no-deps

# Reads every name of the corpus and says how many structures are equal, refused and different.
# Example: make corpus CORPUS_ARGS="--family spiro --list different"
.PHONY: corpus
corpus:
	cargo run --locked --release -p naming-corpus -- $(CORPUS_ARGS)

# The time of loading and reading, the work of a name, and the answers to hostile texts.
.PHONY: measure
measure:
	cargo run --locked --release -p naming-corpus -- --measure

# Tries made-up names for FUZZ_SECONDS. It needs `cargo install cargo-fuzz --version 0.13.2 --locked`
# and the nightly toolchain below. A text that fails is kept in fuzz/artifacts/.
# The checks of memory make it about a hundred times slower than the library is, so a text is called
# slow after 60 seconds.
# On Windows, libFuzzer needs the linker of Visual Studio and, on the PATH, the folder of
# clang_rt.asan_dynamic-x86_64.dll: VC/Tools/MSVC/<version>/bin/Hostx64/x64.
FUZZ_TOOLCHAIN := nightly-2026-11-22
FUZZ_SECONDS ?= 60
.PHONY: fuzz
fuzz: export CARGO_TARGET_X86_64_PC_WINDOWS_MSVC_LINKER := link.exe
fuzz: export RUSTC_WRAPPER :=
fuzz:
	"$(PYTHON)" -B scripts/fuzz_seeds.py
	cargo +$(FUZZ_TOOLCHAIN) fuzz run read -- \
		-max_total_time=$(FUZZ_SECONDS) -max_len=512 -timeout=60 -dict=fuzz/words.dict

# Compiles every crate with the `rust-version` declared in the manifests, which must be the same
# everywhere. It only proves that the code compiles: the lints belong to the pinned toolchain.
.PHONY: msrv
msrv:
	@versions=$$(cargo metadata --locked --no-deps --format-version 1 | grep -o '"rust_version":[^,}]*' | sort -u); \
	if [ "$$(printf '%s\n' "$$versions" | grep -c '"rust_version":"')" -ne 1 ] || printf '%s' "$$versions" | grep -q null; then \
		echo "Every crate of the workspace must declare the same rust-version. Found:" >&2; \
		printf '%s\n' "$$versions" >&2; \
		exit 1; \
	fi; \
	msrv=$$(printf '%s' "$$versions" | sed 's/.*:"\(.*\)"/\1/'); \
	echo "declared rust-version: $$msrv"; \
	rustup run "$$msrv" rustc --version >/dev/null 2>&1 || rustup toolchain install "$$msrv" --profile minimal; \
	CARGO_BUILD_WARNINGS=allow cargo +"$$msrv" check $(WORKSPACE_FLAGS) --all-targets

# The part of `deny.toml` that needs no advisory database, so it gives the same answer offline.
.PHONY: deny-local
deny-local:
	@cargo deny --version >/dev/null 2>&1 || { \
		echo "cargo-deny is missing: run 'cargo install cargo-deny --version 0.20.2 --locked'." >&2; \
		exit 1; \
	}
	cargo deny --locked check bans licenses sources

# All of `deny.toml`. It downloads the RustSec advisory database.
.PHONY: deny
deny:
	cargo deny --locked check

# The existing tests that the commits of the branch weaken without a `Test-Change:` line. It is not
# in `tidy`, so that unfinished work can still be pushed.
.PHONY: weakened-tests
weakened-tests:
	@"$(PYTHON)" -B scripts/weakened_tests.py --base "$(PR_BASE)" --head "$(PR_HEAD)"

# Shows that the tests of a fix fail without it: make prove-regression TESTS="first_test second_test"
# It compiles the crate from nothing in a temporary worktree, so `make check` leaves it out.
.PHONY: prove-regression
prove-regression:
	@"$(PYTHON)" -B scripts/prove_regression.py --base "$(PR_BASE)" --head "$(PR_HEAD)" $(TESTS)
