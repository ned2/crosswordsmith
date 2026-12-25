/* web.c - the browser entry points. solve() returns "outcome reward id:start:dir,...";
   the string lives until the next call. */
#include <emscripten.h>
#include "mercury_imp.h"
#include "main.mh"
#include "gc.h"
extern void mercury_init(int argc, char **argv, void *stackbottom);
static size_t used;
EMSCRIPTEN_KEEPALIVE void init(void)
{   static char *argv[] = { "search", NULL }; int bottom;
    mercury_init(1, argv, &bottom); arena_mark(); }
EMSCRIPTEN_KEEPALIVE const char *solve(const char *words, int size, int seed)
{   MR_String answer;
    arena_reset();
    search_solve((MR_String) words, size, seed, &answer);
    return answer; }
EMSCRIPTEN_KEEPALIVE int bytes_used(void)
{   used = arena_reset(); return (int) used; }
