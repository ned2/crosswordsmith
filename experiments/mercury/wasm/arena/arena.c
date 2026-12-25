#include <stdlib.h>
#include <stdio.h>
#include "gc.h"
/* Chunks are kept and reused. New chunks are zeroed; reused memory is not, which is
   fine for the runtime's allocation macros: they fill every word they ask for. */
typedef struct chunk { struct chunk *next; char *end; char data[]; } chunk;
char *arena_next, *arena_end;
int arena_dont_gc = 1, GC_quiet = 1, GC_all_interior_pointers = 1;
GC_word GC_gc_no;
char *GC_stackbottom;
static chunk *first, *cur, *mark_chunk;
static char *mark_next;
static size_t full, mark_full;
void *arena_grow(size_t n)
{   chunk *c = cur ? cur->next : NULL;
    if (cur) full += arena_next - cur->data;
    if (!c || (size_t)(c->end - c->data) < n) {
        size_t size = n > (1 << 20) ? n : (1 << 20);
        chunk *d = calloc(1, sizeof(chunk) + size);
        if (!d) { fputs("arena: out of memory\n", stderr); exit(2); }
        d->end = d->data + size; d->next = c;
        if (cur) cur->next = d; else first = d;
        c = d;
    }
    cur = c; arena_next = c->data + n; arena_end = c->end;
    return c->data;
}
void arena_mark(void) { if (!cur) arena_grow(0); mark_chunk = cur; mark_next = arena_next; mark_full = full; }
size_t arena_reset(void)
{   size_t used = full + (arena_next - cur->data) - mark_full - (mark_next - mark_chunk->data);
    cur = mark_chunk; arena_next = mark_next; arena_end = cur->end; full = mark_full;
    return used;
}
void *GC_realloc(void *p, size_t n)     /* old size unknown: copy what is there */
{   char *q = GC_malloc(n); if (p) memmove(q, p, n); return q; }
