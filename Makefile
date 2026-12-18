CC      ?= gcc
CFLAGS  ?= -O3 -march=native -Wno-unused-result
LDLIBS  = -lm
BIN     = bin

EXPERIMENTS = search climb climb2 opt20 robust robust20 xstruct xdeg xdeg2 perturb perturb2 hctest phtest ex210 family p0near

.PHONY: all clean verify
all: $(BIN)/check $(addprefix $(BIN)/,$(EXPERIMENTS))

$(BIN):
	mkdir -p $(BIN)

$(BIN)/check: src/check.c src/lib/pf4.h | $(BIN)
	$(CC) $(CFLAGS) -o $@ $< $(LDLIBS)

$(BIN)/%: src/experiments/%.c src/lib/*.h | $(BIN)
	$(CC) $(CFLAGS) -o $@ $< $(LDLIBS)

verify:
	./scripts/verify_all.sh

clean:
	rm -rf $(BIN)
