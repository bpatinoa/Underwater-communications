CC      ?= cc
CFLAGS  ?= -O3 -std=c11 -Wall -Wextra -Wpedantic
LDLIBS   = -lm -lpthread

CORE = core/phase.c core/mc.c core/channel.c core/link.c
SERVER = server/main.c server/api.c server/http.c

all: build/uwoc

build/uwoc: $(CORE) $(SERVER) core/uwoc.h server/server.h
	@mkdir -p build
	$(CC) $(CFLAGS) -o $@ $(CORE) $(SERVER) $(LDLIBS)

build/test_core: $(CORE) tests/test_core.c core/uwoc.h
	@mkdir -p build
	$(CC) $(CFLAGS) -o $@ $(CORE) tests/test_core.c $(LDLIBS)

test: build/test_core
	./build/test_core

run: build/uwoc
	./build/uwoc serve --port 8090

clean:
	rm -rf build

.PHONY: all test run clean
