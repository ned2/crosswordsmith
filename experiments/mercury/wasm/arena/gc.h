/* gc.h - stands in for the Boehm collector, which cannot see WebAssembly locals.
   Memory comes from an arena. arena_mark() after start-up, arena_reset() between
   requests: a request's garbage is dropped all at once. */
#ifndef GC_H
#define GC_H
#include <stddef.h>
#include <string.h>
typedef unsigned long GC_word;
typedef GC_word GC_hidden_pointer;
typedef void (*GC_finalization_proc)(void *, void *);
typedef void *(*GC_oom_func)(size_t);
#define GC_CALLBACK
#define GC_ALLOW_REGISTER_THREADS 0
#define GC_I_HIDE_POINTERS 1
#define GC_HIDE_POINTER(p) (~(GC_word)(p))
#define GC_REVEAL_POINTER(p) ((void *)~(GC_word)(p))
extern char *arena_next, *arena_end;
extern void *arena_grow(size_t bytes);
static inline void *GC_malloc(size_t n)
{   n = (n + 7) & ~(size_t)7;
    if ((size_t)(arena_end - arena_next) < n) return arena_grow(n);
    void *p = arena_next; arena_next += n; return p;
}
extern void arena_mark(void);
extern size_t arena_reset(void);            /* bytes used since the mark */
extern void *GC_realloc(void *, size_t);
#define GC_MALLOC(n) GC_malloc(n)
#define GC_MALLOC_ATOMIC(n) GC_malloc(n)
#define GC_malloc_atomic(n) GC_malloc(n)
#define GC_MALLOC_UNCOLLECTABLE(n) GC_malloc(n)
#define GC_malloc_uncollectable(n) GC_malloc(n)
#define GC_REALLOC(p, n) GC_realloc(p, n)
#define GC_FREE(p) ((void)(p))
#define GC_free(p) ((void)(p))
#define GC_NEW(t) ((t *)GC_malloc(sizeof(t)))
#define GC_MALLOC_WORDS(res, n, k) ((res) = GC_malloc((n) * sizeof(void *)))
#define GC_MALLOC_ATOMIC_WORDS(res, n, k) ((res) = GC_malloc((n) * sizeof(void *)))
#define GC_INIT() ((void)0)
#define GC_gcollect() ((void)0)
#define GC_REGISTER_DISPLACEMENT(n) ((void)0)
#define GC_register_finalizer(a, b, c, d, e) ((void)0)
#define GC_REGISTER_FINALIZER(a, b, c, d, e) ((void)0)
#define GC_is_visible(p) (p)
#define GC_get_heap_size() ((size_t)0)
#define GC_set_oom_fn(f) ((void)0)
#define GC_get_free_space_divisor() 0
#define GC_dont_gc arena_dont_gc
extern int arena_dont_gc, GC_quiet, GC_all_interior_pointers;
extern GC_word GC_gc_no;
extern char *GC_stackbottom;
struct GC_stack_base { void *mem_base; };
#define GC_SUCCESS 0
#define GC_get_stack_base(sb) ((sb)->mem_base = 0, 1)
#define GC_disable() ((void)0)
#define GC_enable() ((void)0)
#define GC_start_performance_measurement() ((void)0)
#define GC_set_free_space_divisor(n) ((void)0)
#define GC_get_gc_no() ((GC_word)0)
#define GC_get_full_gc_total_time() 0UL
#define GC_get_bytes_since_gc() ((size_t)0)
#endif
