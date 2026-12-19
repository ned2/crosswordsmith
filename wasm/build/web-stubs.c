/* web-stubs.c: link-time stubs for the crosswordsmith-web profile image.

   build-wasm.sh step 2.6 links this object BEFORE src/libswipl.a and the
   zlib/minizip archives, so its definitions satisfy the references and the
   linker never pulls the archive members that hold the real code. Nothing in
   the pinned SWI tree changes; the full-registry node swipl.js keeps it all.

   Every stub is unreachable from the browser app (wasm/README.md, "Link-time
   stubs"); each fails cleanly (an error code, or a Prolog resource error)
   rather than trapping, should a future caller reach it. Including the real
   headers makes the compiler reject any prototype drift on a pin bump, and the
   build fails on any wasm-ld "signature mismatch" as a second check.

   1. Zip WRITING (zlib deflate + minizip zip.c). The browser only reads zips
      (boot.prc / the saved state); qsave and zip_open(write) never run there.
      pl-zip.c's writer path is the only referrer of these symbols.
   2. The bisim and tai foreign-predicate tables. GD->foreign.signature, part
      of the ABI string checked against the ABI file at boot, hashes each
      table entry's name, arity and flags, so the tables must stay IDENTICAL
      (build-wasm.sh diffs them against the pinned PRED_DEFs); only the
      implementations go. No app or shipped library calls term_minimal/2,
      term_factorized/3,4, term_automaton/2, automaton_minimal/2,3,
      stamp_date_time/3, date_time_stamp/2 or format_time/3,4 (boot's
      messages.pl calls format_time only for a message context including
      `time`; the default is [thread]).
   3. term_canonical_form(): pl-termhash.c calls it only for variant_sha1/2 /
      variant_hash/2 of a CYCLIC term; that now raises a resource error. */

#include <stdbool.h>
#include <stddef.h>
#include <SWI-Prolog.h>
#include "minizip/zip.h"        /* includes zlib.h */

#define REMOVED "predicate_not_in_web_build"

/* --- 1. zip writing ----------------------------------------------------- */

int ZEXPORT
deflateInit2_(z_streamp strm, int level, int method, int windowBits,
              int memLevel, int strategy, const char *version, int stream_size)
{ return Z_STREAM_ERROR; }

int ZEXPORT
deflate(z_streamp strm, int flush)
{ return Z_STREAM_ERROR; }

int ZEXPORT
deflateEnd(z_streamp strm)
{ return Z_STREAM_ERROR; }

zipFile ZEXPORT
zipOpen2_64(const void *pathname, int append, zipcharpc *globalcomment,
            zlib_filefunc64_def *pzlib_filefunc_def)
{ return NULL; }

int ZEXPORT
zipOpenNewFileInZip4_64(zipFile file, const char *filename,
                        const zip_fileinfo *zipfi,
                        const void *extrafield_local,
                        size_t size_extrafield_local,
                        const void *extrafield_global,
                        size_t size_extrafield_global,
                        const char *comment, int method, int level, int raw,
                        int windowBits, int memLevel, int strategy,
                        const char *password, uLong crcForCrypting,
                        uLong versionMadeBy, uLong flagBase, int zip64)
{ return ZIP_INTERNALERROR; }

int ZEXPORT
zipWriteInFileInZip(zipFile file, const void *buf, size_t len)
{ return ZIP_INTERNALERROR; }

int ZEXPORT
zipCloseFileInZip(zipFile file)
{ return ZIP_INTERNALERROR; }

int ZEXPORT
zipClose(zipFile file, const char *global_comment)
{ return ZIP_INTERNALERROR; }

/* --- 2. bisim + tai: identical tables, one stub implementation ---------- */

static foreign_t
removed_va(term_t t0, size_t arity, control_t ctx)
{ return PL_resource_error(REMOVED); }

/* PRED_DEF(name, arity, fname, 0) expands to
   { name, arity, <fn>, 0|PL_FA_VARARGS }: the same name/arity/flags here.
   build-wasm.sh extracts these "name", arity pairs and compares them with
   the pinned sources. */
#define STUB(name, arity) { name, arity, (pl_function_t)removed_va, PL_FA_VARARGS },

const PL_extension PL_predicates_from_bisim[] = {
  STUB("term_minimal",        2)
  STUB("$term_canonical_form", 2)
  STUB("term_factorized",     3)
  STUB("term_factorized",     4)
  STUB("term_automaton",      2)
  STUB("automaton_minimal",   2)
  STUB("automaton_minimal",   3)
  { NULL, 0, NULL, 0 }
};

const PL_extension PL_predicates_from_tai[] = {
  STUB("stamp_date_time", 3)
  STUB("date_time_stamp", 2)
  STUB("format_time",     3)
  STUB("format_time",     4)
  { NULL, 0, NULL, 0 }
};

/* --- 3. canonical form of cyclic terms ---------------------------------- */

/* pl-bisim.h: bool term_canonical_form(term_t t, term_t form, bool *attvars),
   an LDFUNC: the engine's local data goes FIRST (pl-builtin.h). */
bool
term_canonical_form___LD(void *ld, term_t t, term_t form, bool *attvars)
{ return PL_resource_error(REMOVED); }
