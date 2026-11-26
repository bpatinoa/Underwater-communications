/*
 * http.c - A small HTTP/1.1 server: static files and the JSON API.
 * One thread per connection; every response closes the connection.
 */
#include "server.h"

#include <arpa/inet.h>
#include <errno.h>
#include <netinet/in.h>
#include <pthread.h>
#include <signal.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/socket.h>
#include <sys/time.h>
#include <unistd.h>

static char g_webdir[1024];

static const char *content_type(const char *path)
{
    const char *dot = strrchr(path, '.');
    if (!dot)
        return "application/octet-stream";
    if (!strcmp(dot, ".html"))
        return "text/html; charset=utf-8";
    if (!strcmp(dot, ".js"))
        return "text/javascript; charset=utf-8";
    if (!strcmp(dot, ".css"))
        return "text/css; charset=utf-8";
    if (!strcmp(dot, ".svg"))
        return "image/svg+xml";
    if (!strcmp(dot, ".json"))
        return "application/json";
    return "application/octet-stream";
}

static void send_all(int fd, const char *buf, size_t len)
{
    while (len > 0) {
        ssize_t n = send(fd, buf, len, 0);
        if (n <= 0) {
            if (n < 0 && errno == EINTR)
                continue;
            return;
        }
        buf += n;
        len -= (size_t)n;
    }
}

static void respond(int fd, int status, const char *ctype, const char *body, size_t len)
{
    char head[256];
    const char *text = status == 200 ? "OK" : status == 404 ? "Not Found" : "Bad Request";
    int n = snprintf(head, sizeof head,
                     "HTTP/1.1 %d %s\r\nContent-Type: %s\r\nContent-Length: %zu\r\n"
                     "Cache-Control: no-store\r\nConnection: close\r\n\r\n",
                     status, text, ctype, len);
    send_all(fd, head, (size_t)n);
    send_all(fd, body, len);
}

static int safe_path(const char *p)
{
    if (p[0] != '/' || strstr(p, ".."))
        return 0;
    for (; *p; p++) {
        char c = *p;
        int ok = (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z') || (c >= '0' && c <= '9') ||
                 c == '/' || c == '.' || c == '_' || c == '-';
        if (!ok)
            return 0;
    }
    return 1;
}

static void serve_file(int fd, const char *path)
{
    char full[2048];
    if (!safe_path(path)) {
        respond(fd, 400, "text/plain", "bad path\n", 9);
        return;
    }
    snprintf(full, sizeof full, "%s%s", g_webdir, strcmp(path, "/") ? path : "/index.html");
    FILE *f = fopen(full, "rb");
    if (!f) {
        respond(fd, 404, "text/plain", "not found\n", 10);
        return;
    }
    fseek(f, 0, SEEK_END);
    long size = ftell(f);
    fseek(f, 0, SEEK_SET);
    char *body = size >= 0 ? malloc((size_t)size + 1) : NULL;
    if (body && fread(body, 1, (size_t)size, f) == (size_t)size)
        respond(fd, 200, content_type(full), body, (size_t)size);
    else
        respond(fd, 404, "text/plain", "not found\n", 10);
    free(body);
    fclose(f);
}

static void *handle(void *arg)
{
    int fd = (int)(intptr_t)arg;
    struct timeval tv = {5, 0};
    setsockopt(fd, SOL_SOCKET, SO_RCVTIMEO, &tv, sizeof tv);

    char req[8192];
    size_t have = 0;
    while (have < sizeof req - 1) {
        ssize_t n = recv(fd, req + have, sizeof req - 1 - have, 0);
        if (n <= 0)
            break;
        have += (size_t)n;
        req[have] = 0;
        if (strstr(req, "\r\n\r\n"))
            break;
    }
    req[have] = 0;

    char method[8], target[4096];
    if (sscanf(req, "%7s %4095s", method, target) == 2 && !strcmp(method, "GET")) {
        char *query = strchr(target, '?');
        if (query)
            *query++ = 0;
        if (!strncmp(target, "/api/", 5)) {
            size_t len = 0;
            int status = 200;
            char *body = api_handle(target, query ? query : "", &len, &status);
            if (body)
                respond(fd, status, "application/json", body, len);
            else
                respond(fd, 404, "application/json", "{\"error\":\"not found\"}", 21);
            free(body);
        } else {
            serve_file(fd, target);
        }
    } else if (have > 0) {
        respond(fd, 400, "text/plain", "bad request\n", 12);
    }
    close(fd);
    return NULL;
}

int http_serve(const char *host, int port, const char *webdir)
{
    snprintf(g_webdir, sizeof g_webdir, "%s", webdir);
    signal(SIGPIPE, SIG_IGN);

    int srv = socket(AF_INET, SOCK_STREAM, 0);
    if (srv < 0) {
        perror("socket");
        return 1;
    }
    int one = 1;
    setsockopt(srv, SOL_SOCKET, SO_REUSEADDR, &one, sizeof one);
    struct sockaddr_in addr;
    memset(&addr, 0, sizeof addr);
    addr.sin_family = AF_INET;
    addr.sin_port = htons((uint16_t)port);
    if (inet_pton(AF_INET, host, &addr.sin_addr) != 1) {
        fprintf(stderr, "direccion no valida: %s\n", host);
        return 1;
    }
    if (bind(srv, (struct sockaddr *)&addr, sizeof addr) != 0 || listen(srv, 64) != 0) {
        perror("bind/listen");
        return 1;
    }
    printf("Simulador UWOC en http://%s:%d  (Ctrl+C para detener)\n",
           strcmp(host, "0.0.0.0") ? host : "localhost", port);
    fflush(stdout);

    for (;;) {
        int fd = accept(srv, NULL, NULL);
        if (fd < 0) {
            if (errno == EINTR)
                continue;
            perror("accept");
            return 1;
        }
        pthread_t th;
        pthread_attr_t at;
        pthread_attr_init(&at);
        pthread_attr_setdetachstate(&at, PTHREAD_CREATE_DETACHED);
        if (pthread_create(&th, &at, handle, (void *)(intptr_t)fd) != 0)
            close(fd);
        pthread_attr_destroy(&at);
    }
}
