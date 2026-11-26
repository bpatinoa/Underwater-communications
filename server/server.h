/* server.h - local HTTP front end of the simulator. */
#ifndef UWOC_SERVER_H
#define UWOC_SERVER_H

#include <stddef.h>

typedef struct {
    char *buf;
    size_t len, cap;
    int failed;
} sbuf;

void sb_printf(sbuf *s, const char *fmt, ...) __attribute__((format(printf, 2, 3)));
void sb_num(sbuf *s, double x); /* JSON number, null when not finite */

/* Answers /api/... requests. Returns a malloc'd JSON body, or NULL when the
 * path is unknown. *status receives the HTTP status. */
char *api_handle(const char *path, const char *query, size_t *len, int *status);

/* Serves the web directory and the API until the process is stopped. */
int http_serve(const char *host, int port, const char *webdir);

#endif
