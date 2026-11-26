/*
 * main.c - Command line of the simulator.
 *
 *   uwoc serve [--port 8090] [--host 127.0.0.1] [--web web]
 *   uwoc run   "range=10&a=0.179&b=0.219&photons=1000000"
 */
#include "server.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int usage(void)
{
    fprintf(stderr, "uso:\n"
                    "  uwoc serve [--port 8090] [--host 127.0.0.1] [--web web]\n"
                    "  uwoc run \"range=10&a=0.179&b=0.219&photons=1000000\"\n");
    return 2;
}

int main(int argc, char **argv)
{
    if (argc < 2)
        return usage();
    if (!strcmp(argv[1], "serve")) {
        const char *host = "127.0.0.1", *web = "web";
        int port = 8090;
        for (int i = 2; i + 1 < argc; i += 2) {
            if (!strcmp(argv[i], "--port"))
                port = atoi(argv[i + 1]);
            else if (!strcmp(argv[i], "--host"))
                host = argv[i + 1];
            else if (!strcmp(argv[i], "--web"))
                web = argv[i + 1];
            else
                return usage();
        }
        return http_serve(host, port, web);
    }
    if (!strcmp(argv[1], "run")) {
        char query[4096];
        snprintf(query, sizeof query, "%s&lite=1", argc > 2 ? argv[2] : "");
        size_t len = 0;
        int status = 200;
        char *body = api_handle("/api/simulate", query, &len, &status);
        if (!body)
            return 1;
        fwrite(body, 1, len, stdout);
        fputc('\n', stdout);
        free(body);
        return status == 200 ? 0 : 1;
    }
    return usage();
}
