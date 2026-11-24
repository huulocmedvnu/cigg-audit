# Thin entry points; all logic lives in workflow/. ROOT is the working directory for downloads and outputs.
ROOT ?= $(CURDIR)/run
FAST ?= $(CURDIR)/out/fast
export ROOT

.PHONY: check test build verify-fast all verify clean-fast

# code quality: formatting, lints and unit tests of the statistical primitives
check:
	cargo fmt --check
	cargo clippy --release --features h5_114 --all-targets -- -D warnings
	cargo test --release --features h5_114

test:
	cargo test --release --features h5_114

build:
	cargo build --release --features h5_114

# Tier 1 (minutes, no downloads): decision lines of the committed tables against config/criteria.tsv, then every
# figure redrawn from the committed tables into $(FAST)
verify-fast:
	RESULTS=$(CURDIR)/results bash workflow/check_criteria.sh
	RESULTS=$(CURDIR)/results ROOT=$(FAST) bash workflow/10_figures.sh
	@echo "figures written to $(FAST)/figures"

# Tier 2 (about a day, about 300 GB transferred, peak disk about 60 GB): every step from the public data, then a
# file-by-file comparison with the committed tables (workflow/verify.sh)
all:
	bash workflow/run_all.sh

verify:
	bash workflow/verify.sh

clean-fast:
	rm -rf $(FAST)
