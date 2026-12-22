CC      ?= gcc
CFLAGS  ?= -O3 -march=native
LIBS     = -lgmp
BIN      = bin

all: $(BIN)/check $(BIN)/bench_ops $(BIN)/bench_keygen $(BIN)/bench_candidates \
     $(BIN)/bench_trialdiv $(BIN)/diag_drift $(BIN)/aks $(BIN)/census

$(BIN):
	mkdir -p $(BIN)

$(BIN)/check:            src/check.c            src/ptests.h | $(BIN)
	$(CC) $(CFLAGS) -o $@ $< $(LIBS)
$(BIN)/bench_ops:        src/bench_ops.c        src/ptests.h | $(BIN)
	$(CC) $(CFLAGS) -o $@ $< $(LIBS)
$(BIN)/bench_keygen:     src/bench_keygen.c     src/ptests.h | $(BIN)
	$(CC) $(CFLAGS) -o $@ $< $(LIBS)
$(BIN)/bench_candidates: src/bench_candidates.c src/ptests.h | $(BIN)
	$(CC) $(CFLAGS) -o $@ $< $(LIBS) -lm
$(BIN)/bench_trialdiv:   src/bench_trialdiv.c                | $(BIN)
	$(CC) $(CFLAGS) -o $@ $< $(LIBS)
$(BIN)/diag_drift:       src/diag_drift.c                    | $(BIN)
	$(CC) $(CFLAGS) -o $@ $< $(LIBS)
$(BIN)/aks:              src/aks.c                           | $(BIN)
	$(CC) $(CFLAGS) -o $@ $< $(LIBS) -lm
$(BIN)/census:           src/census.c                        | $(BIN)
	$(CC) $(CFLAGS) -o $@ $< $(LIBS)

check: $(BIN)/check $(BIN)/aks
	./$(BIN)/check
	./$(BIN)/aks --check

tables: ; python3 src/model.py
figures: ; python3 src/figures.py
clean: ; rm -rf $(BIN)

.PHONY: all check tables figures clean
