# Reproducible build and verification Makefile for WP67
# (Two-Vortex Planar Abelian-Higgs Spectral Wall Threshold)

CC      := gcc
CXX     := g++
PYTHON  := python3
CFLAGS_BASE := -std=c99 -pedantic-errors -Wall -Wextra -Werror \
               -fno-fast-math -ffp-contract=off -frounding-math \
               -mno-fma -mno-80387 -fno-builtin

BIN_O0  := code/ah_cert_O0
BIN_O2  := code/ah_cert_O2
BIN_UB  := code/ah_cert_ub
BIN_GEN := code/ah_gen_witness

.PHONY: all build audit sabotage points crossing boxes boxes-parallel parity-spot parity-full verify-arb verify-lean figures check-sums clean

all: build audit sabotage

build: $(BIN_O0) $(BIN_O2) $(BIN_UB)

$(BIN_O0): code/ah_cert.c code/ah_interval.h code/ah_witness.h
	$(CC) $(CFLAGS_BASE) -O0 -o $@ code/ah_cert.c

$(BIN_O2): code/ah_cert.c code/ah_interval.h code/ah_witness.h
	$(CC) $(CFLAGS_BASE) -O2 -o $@ code/ah_cert.c

$(BIN_UB): code/ah_cert.c code/ah_interval.h code/ah_witness.h
	$(CC) $(CFLAGS_BASE) -O1 -fsanitize=undefined -fno-sanitize-recover=all -o $@ code/ah_cert.c

$(BIN_GEN): code/ah_gen_witness.cpp
	$(CXX) -O3 -fopenmp -o $@ code/ah_gen_witness.cpp -lm

witness: $(BIN_GEN)
	$(BIN_GEN) code/ah_witness.h

audit: build
	@set -e; \
	for b in $(BIN_O0) $(BIN_O2) $(BIN_UB); do \
	  mnem=$$(objdump -d "$$b" | awk -F '\t' 'NF >= 3 { split($$3, a, /[[:space:]]+/); print a[1] }'); \
	  ldout=$$(ldd "$$b"); \
	  fma=$$(printf '%s\n' "$$mnem" | grep -cE '^v?(fmadd|fmsub|fnmadd|fnmsub|fmaddsub|fmsubadd)' || true); \
	  hws=$$(printf '%s\n' "$$mnem" | grep -cE '^v?sqrt(sd|ss|pd|ps)' || true); \
	  x87=$$(printf '%s\n' "$$mnem" | grep -cE '^f(ld|st|add|sub|mul|div|sqrt|sin|cos|yl2x|2xm1|ptan|patan)' || true); \
	  libm=$$(printf '%s\n' "$$ldout" | grep -c 'libm' || true); \
	  echo "$$b: FMA=$$fma hwsqrt=$$hws x87=$$x87 libm=$$libm"; \
	  test "$$fma" -eq 0; \
	  test "$$hws" -eq 0; \
	  test "$$x87" -eq 0; \
	  if [ "$$b" != "$(BIN_UB)" ]; then test "$$libm" -eq 0; fi; \
	done

sabotage: $(BIN_O2)
	./$(BIN_O2) --sabotage

points: $(BIN_O2)
	./$(BIN_O2) --points

crossing: $(BIN_O2)
	./$(BIN_O2) --crossing

boxes: $(BIN_O2)
	./$(BIN_O2) --boxes

boxes-parallel: $(BIN_O2)
	@set -e; \
	mkdir -p results/shards_O2; \
	rm -f results/shards_O2/shard_*.out; \
	pids=""; \
	for k in $$(seq 0 15); do \
	  nice -n 19 ./$(BIN_O2) --shard $$k 16 > results/shards_O2/shard_$$k.out 2>&1 & \
	  pids="$$pids $$!"; \
	done; \
	for pid in $$pids; do \
	  wait "$$pid"; \
	done; \
	bad=$$(grep -h "status=" results/shards_O2/shard_*.out | grep -cv "status=OK" || true); \
	test "$$bad" -eq 0; \
	got=$$(grep -h "^BOX .*status=OK" results/shards_O2/shard_*.out | awk '{print $$2}' | sort -n); \
	exp=$$(seq 0 63); \
	test "$$got" = "$$exp"; \
	echo "64/64 BOXES CERTIFIED OK (exact unique index set 0..63 with status=OK verified)"

parity-spot: build
	@set -e; \
	mkdir -p results/parity; \
	for p in 0 1 2 3; do \
	  ./$(BIN_O0) --point $$p > results/parity/pt$${p}_O0.out; \
	  ./$(BIN_O2) --point $$p > results/parity/pt$${p}_O2.out; \
	  ./$(BIN_UB) --point $$p > results/parity/pt$${p}_ub.out; \
	  diff -u results/parity/pt$${p}_O0.out results/parity/pt$${p}_O2.out; \
	  diff -u results/parity/pt$${p}_O2.out results/parity/pt$${p}_ub.out; \
	done; \
	./$(BIN_O0) --crossing > results/parity/cross_O0.out; \
	./$(BIN_O2) --crossing > results/parity/cross_O2.out; \
	./$(BIN_UB) --crossing > results/parity/cross_ub.out; \
	diff -u results/parity/cross_O0.out results/parity/cross_O2.out; \
	diff -u results/parity/cross_O2.out results/parity/cross_ub.out; \
	for b in 0 37 63; do \
	  ./$(BIN_O0) --box $$b > results/parity/box$${b}_O0.out; \
	  ./$(BIN_O2) --box $$b > results/parity/box$${b}_O2.out; \
	  ./$(BIN_UB) --box $$b > results/parity/box$${b}_ub.out; \
	  diff -u results/parity/box$${b}_O0.out results/parity/box$${b}_O2.out; \
	  diff -u results/parity/box$${b}_O2.out results/parity/box$${b}_ub.out; \
	done; \
	echo "SPOT PARITY -O0 == -O2 == UBSan (4 points + crossing + boxes 0, 37, 63): BYTE-IDENTICAL PASS"

parity-full: build
	@set -e; \
	mkdir -p results/parity_full; \
	rm -f results/parity_full/*.out; \
	for tag in O0 O2 ub; do \
	  bin=code/ah_cert_$$tag; \
	  pids=""; \
	  for k in $$(seq 0 15); do \
	    nice -n 19 ./$$bin --shard $$k 16 > results/parity_full/shard_$${k}_$${tag}.out 2>&1 & \
	    pids="$$pids $$!"; \
	  done; \
	  for pid in $$pids; do wait "$$pid"; done; \
	done; \
	for k in $$(seq 0 15); do \
	  diff -u results/parity_full/shard_$${k}_O0.out results/parity_full/shard_$${k}_O2.out; \
	  diff -u results/parity_full/shard_$${k}_O2.out results/parity_full/shard_$${k}_ub.out; \
	done; \
	bad=$$(grep -h "status=" results/parity_full/shard_*_O2.out | grep -cv "status=OK" || true); \
	test "$$bad" -eq 0; \
	got=$$(grep -h "^BOX .*status=OK" results/parity_full/shard_*_O2.out | awk '{print $$2}' | sort -n); \
	exp=$$(seq 0 63); \
	test "$$got" = "$$exp"; \
	echo "FULL 64-BOX 3-WAY PARITY -O0 == -O2 == UBSan (16/16 SHARDS, exact unique indices 0..63 status=OK): BYTE-IDENTICAL PASS"

verify-arb:
	$(PYTHON) code/verify_arb.py

verify-lean:
	@set -e; \
	cd lean && lake build && \
	for m in AbelianHiggsWall.TaubesBarriers AbelianHiggsWall.CayleyConformal \
	         AbelianHiggsWall.SchurSpectral AbelianHiggsWall.ThresholdCrossing \
	         AbelianHiggsWall; do \
	  lake env leanchecker "$$m"; \
	done && \
	lake env lean AxiomsCheck.lean

figures:
	$(PYTHON) figures/make_figures.py

check-sums:
	sha256sum -c results/SHA256SUMS

clean:
	rm -f $(BIN_O0) $(BIN_O2) $(BIN_UB) $(BIN_GEN)
