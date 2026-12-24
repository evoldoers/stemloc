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
#   make generate     regenerate src/util/logtags.h from the logging
#                     statements in src/ (needs perl)
#   make clean        remove build products

# ---------------------------------------------------------------------------
# Toolchain and flags

PERL ?= perl

ifeq ($(SANITIZE),1)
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
STEMLOC := $(BUILD)/stemloc
endif

# ---------------------------------------------------------------------------
# Targets

.PHONY: all test generate clean

all: $(STEMLOC)

$(STEMLOC): $(OBJS)
	@mkdir -p $(dir $@)
	$(CXX) $(CXXFLAGS) $(LDFLAGS) -o $@ $^ $(LDLIBS)

$(BUILD)/obj/%.o: src/%.cc
	@mkdir -p $(dir $@)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -MMD -MP -c -o $@ $<

generate:
	$(PERL) tools/make-logtags.pl src > src/util/logtags.h.tmp && mv src/util/logtags.h.tmp src/util/logtags.h

test: $(STEMLOC)
	tests/run-tests.sh $(STEMLOC)

clean:
	rm -rf build $(BINDIR)

-include $(OBJS:.o=.d)
