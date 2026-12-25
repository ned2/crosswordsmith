/* place.c (C1) - the search's inner loops in C, over the engine's own Prolog terms.

   legal_placements(Letters, Len, Placed, W, Win, GS, Banned, -List)
       = findall(Start-Dir, legal_placement(...), L0), list_to_set(L0, List)
   legal_count(Letters, Len, Sources, W, Win, GS, Banned, -Count)
       = count_upto2(legal_placement(...), Count)
   loose_placements(Words, Placed, W, Win, GS, Bans, -List)
       = the findall/3 and list_to_set/2 in place_loosely/6

   The grid keeps its logic variables, so the Prolog side still binds and undoes it. */
#include <SWI-Prolog.h>
#include <stdlib.h>
#define MAXLEN 64

static atom_t A_across, A_down;
static functor_t F_minus2, F_loose3;

typedef struct { long top, bottom, left, right; } win_t;
typedef struct { int n; atom_t a[MAXLEN]; } word_t;
typedef struct { term_t lg, bg, tmp; long size; } grid_t;
typedef struct { long *v; int n, cap; } vec_t;

static int get_word(term_t list, word_t *w)
{ term_t l = PL_copy_term_ref(list), h = PL_new_term_ref();
  w->n = 0;
  while ( PL_get_list(l, h, l) )
    if ( w->n == MAXLEN || !PL_get_atom(h, &w->a[w->n++]) ) return FALSE;
  PL_reset_term_refs(l);
  return TRUE;
}
static int long_arg(int i, term_t t, term_t tmp, long *v)
{ return PL_get_arg(i, t, tmp) && PL_get_long(tmp, v); }
static int get_win(term_t t, win_t *w)
{ term_t a = PL_new_term_ref();
  return long_arg(1, t, a, &w->top) && long_arg(2, t, a, &w->bottom) &&
         long_arg(3, t, a, &w->left) && long_arg(4, t, a, &w->right);
}
static int get_grid(term_t gs, long w, grid_t *g)
{ g->lg = PL_new_term_ref(); g->bg = PL_new_term_ref(); g->tmp = PL_new_term_ref(); g->size = w*w;
  return PL_get_arg(1, gs, g->lg) && PL_get_arg(2, gs, g->bg);
}
/* The letter in a cell; 0 if it is still a variable. */
static inline atom_t cell(grid_t *g, term_t grid, long i)
{ atom_t a = 0;
  if ( i < 1 || i > g->size ) return 0;
  _PL_get_arg(i, grid, g->tmp);
  return PL_get_atom(g->tmp, &a) ? a : 0;
}

static int fits(grid_t *g, const word_t *w, long start, int down, long W, int loose)
{ long step = down ? W : 1, side = down ? 1 : W, c = start;
  if ( cell(g, g->lg, start - step) ) return FALSE;
  for ( int i = 0; i < w->n; i++, c += step )
  { atom_t l;
    if ( cell(g, g->bg, c) ) return FALSE;
    l = cell(g, g->lg, c);
    if ( l ? l != w->a[i]
           : !loose && (cell(g, g->lg, c - side) || cell(g, g->lg, c + side)) ) return FALSE;
  }
  return !cell(g, g->lg, c);
}

static int push(vec_t *v, long x)                 /* as list_to_set/2: keep the first */
{ for ( int i = 0; i < v->n; i++ ) if ( v->v[i] == x ) return TRUE;
  if ( v->n == v->cap )
  { long *n = realloc(v->v, sizeof(long) * (v->cap = v->cap ? 2*v->cap : 32));
    if ( !n ) return PL_resource_error("memory");
    v->v = n;
  }
  v->v[v->n++] = x;
  return TRUE;
}
static int get_banned(term_t list, vec_t *v)
{ term_t l = PL_copy_term_ref(list), h = PL_new_term_ref(), a = PL_new_term_ref();
  while ( PL_get_list(l, h, l) )
  { long s; atom_t d;
    if ( !long_arg(1, h, a, &s) || !PL_get_arg(2, h, a) || !PL_get_atom(a, &d) || !push(v, s*2 + (d == A_down)) )
      return FALSE;
  }
  PL_reset_term_refs(l);
  return TRUE;
}

/* Visit crossings in the order of crossing_placement/7. Collects into out, or with
   out == NULL counts up to 2. */
static int scan(const word_t *w, term_t placed, long W, const win_t *win, grid_t *g,
                const vec_t *banned, int loose, vec_t *out, int *count)
{ term_t l = PL_copy_term_ref(placed), pw = PL_new_term_ref(), a = PL_new_term_ref();
  while ( PL_get_list(l, pw, l) )
  { word_t p; long ps; atom_t pd;
    if ( !PL_get_arg(2, pw, a) || !get_word(a, &p) || !PL_get_arg(4, pw, a) || !PL_get_atom(a, &pd) ||
         !long_arg(6, pw, a, &ps) ) return FALSE;
    for ( int v = 0; v < w->n; v++ )
    { int seen = FALSE;
      for ( int k = 0; k < v; k++ ) if ( w->a[k] == w->a[v] ) { seen = TRUE; break; }
      if ( seen ) continue;
      for ( int pp = 0; pp < p.n; pp++ )
      { if ( p.a[pp] != w->a[v] ) continue;
        for ( int i = v; i < w->n; i++ )
        { long start, at; int down = pd == A_across, bad = FALSE;
          if ( w->a[i] != w->a[v] ) continue;
          if ( down )
          { start = ps + pp - W*i;
            if ( start < win->top || start + W*(w->n - 1) > win->bottom ) continue;
          } else
          { long col;
            start = ps + W*pp - i;
            col = (start - 1) % W;
            if ( col < win->left || col + w->n - 1 > win->right ) continue;
          }
          at = start*2 + down;
          for ( int k = 0; k < banned->n; k++ ) if ( banned->v[k] == at ) { bad = TRUE; break; }
          if ( bad || !fits(g, w, start, down, W, loose) ) continue;
          if ( out ) { if ( !push(out, at) ) return FALSE; }
          else if ( ++*count == 2 ) return TRUE;
        }
      }
    }
  }
  PL_reset_term_refs(l);
  return TRUE;
}

static foreign_t legal(term_t letters, term_t placed, term_t tw, term_t twin, term_t gs, term_t tbanned,
                       vec_t *out, int *count)
{ word_t w; win_t win; grid_t g; long W; vec_t banned = {0}; int rc;
  rc = get_word(letters, &w) && PL_get_long(tw, &W) && get_win(twin, &win) && get_grid(gs, W, &g) &&
       get_banned(tbanned, &banned) && scan(&w, placed, W, &win, &g, &banned, FALSE, out, count);
  free(banned.v);
  return rc;
}
static foreign_t legal_placements(term_t letters, term_t len, term_t placed, term_t W, term_t win, term_t gs,
                                  term_t banned, term_t list)
{ vec_t out = {0};
  int rc = legal(letters, placed, W, win, gs, banned, &out, NULL);
  term_t l = PL_new_term_ref(), h = PL_new_term_ref();
  PL_put_nil(l);
  for ( int i = out.n; rc && i-- > 0; )
    rc = PL_unify_term(h, PL_FUNCTOR, F_minus2, PL_LONG, out.v[i] >> 1, PL_ATOM, out.v[i] & 1 ? A_down : A_across) &&
         PL_cons_list(l, h, l) && PL_put_variable(h);
  free(out.v);
  return rc && PL_unify(list, l);
}
static foreign_t legal_count(term_t letters, term_t len, term_t placed, term_t W, term_t win, term_t gs,
                             term_t banned, term_t count)
{ int n = 0;
  return legal(letters, placed, W, win, gs, banned, NULL, &n) && PL_unify_integer(count, n);
}
static foreign_t loose_placements(term_t words, term_t placed, term_t tw, term_t twin, term_t gs, term_t bans,
                                  term_t list)
{ term_t l = PL_copy_term_ref(words), t = PL_new_term_ref(), a = PL_new_term_ref();
  term_t tail = PL_copy_term_ref(list), h = PL_new_term_ref();
  win_t win; grid_t g; long W;
  if ( !PL_get_long(tw, &W) || !get_win(twin, &win) || !get_grid(gs, W, &g) ) return FALSE;
  while ( PL_get_list(l, t, l) )
  { word_t w; long id; vec_t banned = {0}, out = {0};
    int rc = long_arg(1, t, a, &id) && PL_get_arg(3, t, a) && get_word(a, &w) &&
             PL_get_arg(id, bans, a) && get_banned(a, &banned) &&
             scan(&w, placed, W, &win, &g, &banned, TRUE, &out, NULL);
    for ( int i = 0; rc && i < out.n; i++ )
      rc = PL_unify_list(tail, h, tail) &&
           PL_unify_term(h, PL_FUNCTOR, F_loose3, PL_LONG, id, PL_LONG, out.v[i] >> 1,
                         PL_ATOM, out.v[i] & 1 ? A_down : A_across);
    free(banned.v); free(out.v);
    if ( !rc ) return FALSE;
  }
  return PL_unify_nil(tail);
}

install_t install_place(void)
{ A_across = PL_new_atom("across"); A_down = PL_new_atom("down");
  F_minus2 = PL_new_functor(PL_new_atom("-"), 2); F_loose3 = PL_new_functor(PL_new_atom("loose"), 3);
  PL_register_foreign("legal_placements", 8, legal_placements, 0);
  PL_register_foreign("legal_count", 8, legal_count, 0);
  PL_register_foreign("loose_placements", 7, loose_placements, 0);
}
