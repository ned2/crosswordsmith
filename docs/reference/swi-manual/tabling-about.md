
## 7.14 About the tabling implementation

The SWI-Prolog implementation uses *Delimited continuations* (see [section 4.9](delcont.html#sec:4.9) to realise suspension of variant calls. The initial version was written by Benoit Desouter and described in [Desouter *et al.*, 2015](Bibliography.html#DBLP:journals/tplp/DesouterDS15). We moved the main data structures required for tabling, the *answer tables* (see [section 4.14.4](db.html#sec:4.14.4)) and the *worklist* to SWI-Prolog's C core. *Mode directed tabling* ([section 7.3](tabling-mode-directed.html#sec:7.3)) is based on a prototype implementation by Fabrizio Riguzzi.

The implementation of dynamic SCCs, dynamically stratified negation and Well Founded Semantics was initiated by Benjamin Grosof from Kyndi and was realised with a lot of help by Theresa Swift, David Warren and Fabrizio Riguzzi, as well as publications about XSB [Sagonas & Swift, 1998](Bibliography.html#DBLP:journals/toplas/SagonasS98), [Sagonas *et al.*, 2000](Bibliography.html#SAGONAS20001).

The [table/1](tabling-preds.html#table/1) directive wraps the predicate using wrap_predicate/4 from library(prolog_wrap). The wrapper calls the tabling engine with a *closure* that refers to the original clauses. The clauses are not changed: [listing/1](listing.html#listing/1) shows them, preceded by the [table/1](tabling-preds.html#table/1) directive. The wrapper is shown by current_predicate_wrapper/4.
