/* Only the two bounds the runtime asks for; everything counts as a heap address. */
#define GC_least_plausible_heap_addr ((void *) 0)
#define GC_greatest_plausible_heap_addr ((void *) ~0UL)
