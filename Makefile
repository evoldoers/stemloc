# Makefile for stemloc.
#
# Requires GNU make and a C++17 compiler. 'make generate' also needs perl.
#
#   make              build bin/stemloc (optimized)
#   make DEBUG=1      build an unoptimized binary with extra run-time checks,
#                     in build/debug/stemloc
#   make SANITIZE=1   build build/sanitize/stemloc with AddressSanitizer and
#                     UndefinedBehaviorSanitizer
#   make test         run the tests (see tests/README.md)
#   make WASM=1       build build/wasm/stemloc.js and stemloc.wasm, a
#                     WebAssembly module for web browsers (needs Emscripten)
#   make site         assemble the web front end in build/site (needs
#                     Emscripten; see web/README.md)
#   make test WASM=node
#                     build a WebAssembly command-line stemloc that runs
#                     under node, and run the tests on it
#   make generate     regenerate src/util/logtags.h from the logging
#                     statements in src/ (needs perl)
#   make clean        remove build products

# ---------------------------------------------------------------------------
# Toolchain and flags

PERL ?= perl

# Emscripten link flags shared by both WebAssembly builds
WASM_LDFLAGS := -fwasm-exceptions -sALLOW_MEMORY_GROWTH=1 -sMAXIMUM_MEMORY=4GB \
                -sSTACK_SIZE=8MB -sEXIT_RUNTIME=1

ifeq ($(WASM),1)
VARIANT   = wasm
CXX       = em++
EXE       = .js
OPTFLAGS ?= -O3 -fwasm-exceptions
LDFLAGS  += $(WASM_LDFLAGS) -sMODULARIZE=1 -sEXPORT_NAME=createStemloc \
            -sINVOKE_RUN=0 -sENVIRONMENT=web,worker \
            -sEXPORTED_RUNTIME_METHODS=callMain,FS
else ifeq ($(WASM),node)
VARIANT   = wasm-node
CXX       = em++
EXE       = .js
OPTFLAGS ?= -O3 -fwasm-exceptions
LDFLAGS  += $(WASM_LDFLAGS) -sNODERAWFS=1 -sENVIRONMENT=node
else ifeq ($(SANITIZE),1)
VARIANT   = sanitize
SANITIZERS ?= -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer
OPTFLAGS ?= -O1 -g $(SANITIZERS) -D_GLIBCXX_ASSERTIONS
export ASAN_OPTIONS ?= detect_leaks=0
export UBSAN_OPTIONS ?= print_stacktrace=1
else ifeq ($(DEBUG),1)
VARIANT   = debug
OPTFLAGS ?= -g -O0 -D_GLIBCXX_ASSERTIONS
else
VARIANT  ?= release
OPTFLAGS ?= -O3
endif

BUILD  := build/$(VARIANT)
BINDIR := bin

CPPFLAGS += -Isrc
# The sources compile without warnings under these flags, with gcc and clang.
WARNFLAGS ?= -Wall -Wextra
CXXFLAGS  += -std=c++17 $(OPTFLAGS) $(WARNFLAGS)
LDLIBS   += -lm

# ---------------------------------------------------------------------------
# Sources

MODULES := stemloc scfg hmm amap telegraph seq util

SRCS := $(foreach m,$(MODULES),$(wildcard src/$(m)/*.cc))
OBJS := $(patsubst src/%.cc,$(BUILD)/obj/%.o,$(SRCS))

ifeq ($(VARIANT),release)
STEMLOC := $(BINDIR)/stemloc
else
STEMLOC := $(BUILD)/stemloc$(EXE)
endif

# the command that runs it: node, for the WebAssembly command-line build
ifeq ($(WASM),node)
RUN_STEMLOC := $(BUILD)/run-stemloc
else
RUN_STEMLOC := $(STEMLOC)
endif

SITE := build/site
SITE_EXAMPLES := dynalign.trna nanos-tiny.rna tRNA.rna elegans-histone-utrs.rna \
                 k10-3utr.dna dynalign.trna.aligned Nanos-Drosophilae-virilis-melanogaster.folded

# ---------------------------------------------------------------------------
# Targets

.PHONY: all test generate site clean

all: $(STEMLOC)

$(STEMLOC): $(OBJS)
	@mkdir -p $(dir $@)
	$(CXX) $(CXXFLAGS) $(LDFLAGS) -o $@ $^ $(LDLIBS)

$(BUILD)/obj/%.o: src/%.cc
	@mkdir -p $(dir $@)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -MMD -MP -c -o $@ $<

generate:
	$(PERL) tools/make-logtags.pl src > src/util/logtags.h.tmp && mv src/util/logtags.h.tmp src/util/logtags.h

test: $(RUN_STEMLOC)
	tests/run-tests.sh $(RUN_STEMLOC)

$(BUILD)/run-stemloc: $(STEMLOC)
	printf '#!/bin/sh\nexec node "%s" "$$@"\n' "$(abspath $(STEMLOC))" > $@
	chmod +x $@

site:
	$(MAKE) WASM=1
	rm -rf $(SITE)
	mkdir -p $(SITE)/examples
	cp web/index.html web/style.css web/app.js web/worker.js web/structure.js $(SITE)/
	cp build/wasm/stemloc.js build/wasm/stemloc.wasm $(SITE)/
	cp $(addprefix examples/,$(SITE_EXAMPLES)) $(SITE)/examples/

clean:
	rm -rf build $(BINDIR)

-include $(OBJS:.o=.d)
