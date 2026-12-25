/* web-alloc.c: SWI-Prolog's src/pl-alloc.c, with its stacks in malloc() memory.

   build-wasm.sh step 2.6 links this object BEFORE src/libswipl.a, in place of
   the pl-alloc.c member. Nothing in the pinned SWI tree changes.

   Why: pl-alloc.c puts every stack of 32 KB or more in its own mmap() region
   when <sys/mman.h> exists, and shrinks one by unmapping its tail. Emscripten
   has the header, but its munmap() only accepts a whole mapping: the shrink
   fails (pl-alloc.c does not check), the region's recorded length is then
   wrong, and so the unmap that should free it fails as well. Every request
   whose stacks grew large and were then trimmed lost them for the life of the
   worker (test/stack_free.mjs).

   Without the header, pl-alloc.c uses malloc(), realloc() and free(). Under
   Emscripten mmap() is only malloc() plus a memset(), so nothing is lost.
   But that path has a bug of its own on 32-bit targets such as wasm32:
   tmp_malloc() puts a `word` (8 bytes) before the block, and tmp_free() steps
   back over a size_t (4 bytes), so it passes free() the wrong address. Hence
   the two functions below; the build fails if SWI's are still linked.

   Both are fixed upstream after 11.1.2, in 78d718c41 (#1685) and 1194ebb48.
   wasm/README.md, "Stack memory", has the options once the pin includes them. */

#define EMIT_ALLOC_INLINES 1    /* as pl-alloc.c does before this include */
#include "pl-incl.h"            /* config.h, and the real prototypes */
#ifndef HAVE_SYS_MMAN_H
#error "HAVE_SYS_MMAN_H is not set: is web-alloc.c still needed?"
#endif
#undef HAVE_SYS_MMAN_H

#define tmp_free   swi_tmp_free
#define stack_free swi_stack_free
#include "pl-alloc.c"
#undef tmp_free
#undef stack_free

#ifdef MMAP_STACK
#error "pl-alloc.c still maps its stacks: web-alloc.c no longer works"
#endif

void
tmp_free(void *mem)
{ if ( mem )
    free((Word)mem - 1);
}

void
stack_free(void *mem)
{ ATOMIC_SUB(&GD->statistics.stack_space, tmp_malloc_size(mem));
  tmp_free(mem);
}
