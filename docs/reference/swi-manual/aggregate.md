
## A.1 library(aggregate): Aggregation operators on backtrackable predicates

Compatibility  
Quintus, SICStus 4. The [forall/2](forall2.html#forall/2) is a SWI-Prolog built-in and [term_variables/3](manipterm.html#term_variables/3) is a SWI-Prolog built-in with **different semantics**. The [foldall/4](aggregate.html#foldall/4) primitive is a SWI-Prolog addition.

To be done  
\- Analysing the aggregation template and compiling a predicate for the list aggregation can be done at compile time.\
- [aggregate_all/3](aggregate.html#aggregate_all/3) can be rewritten to run in constant space using non-backtrackable assignment on a term.

This library provides aggregating operators over the solutions of a predicate. The operations are a generalisation of the [bagof/3](allsolutions.html#bagof/3), [setof/3](allsolutions.html#setof/3) and [findall/3](allsolutions.html#findall/3) built-in predicates. Aggregations that can be computed incrementally avoid [findall/3](allsolutions.html#findall/3) and run in constant memory. The defined aggregation operations are counting, computing the sum, minimum, maximum, a bag of solutions and a set of solutions. We first give a simple example, computing the country with the smallest area:

```

smallest_country(Name, Area) :-
    aggregate(min(A, N), country(N, A), min(Area, Name)).
```

There are four aggregation predicates ([aggregate/3](aggregate.html#aggregate/3), [aggregate/4](aggregate.html#aggregate/4), [aggregate_all/3](aggregate.html#aggregate_all/3) and [aggregate_all/4](aggregate.html#aggregate_all/4)), distinguished on two properties.

- aggregate vs. aggregate_all\
  The aggregate predicates use [setof/3](allsolutions.html#setof/3) ([aggregate/4](aggregate.html#aggregate/4)) or [bagof/3](allsolutions.html#bagof/3) ([aggregate/3](aggregate.html#aggregate/3)), dealing with existential qualified variables (`Var^Goal`) and providing multiple solutions for the remaining free variables in `Goal`. The [aggregate_all/3](aggregate.html#aggregate_all/3) predicate uses [findall/3](allsolutions.html#findall/3), implicitly qualifying all free variables and providing exactly one solution, while [aggregate_all/4](aggregate.html#aggregate_all/4) uses [sort/2](builtinlist.html#sort/2) over solutions that Discriminator (see below) generated using [findall/3](allsolutions.html#findall/3).

- The Discriminator argument\
  The versions with 4 arguments deduplicate redundant solutions of Goal. Solutions for which both the template variables and Discriminator are identical will be treated as one solution. For example, if we wish to compute the total population of all countries, and for some reason `country(belgium, 11000000)` may succeed twice, we can use the following to avoid counting the population of Belgium twice:

  ```

  aggregate(sum(P), Name, country(Name, P), Total)
  ```

All aggregation predicates support the following operators below in Template. In addition, they allow for an arbitrary named compound term, where each of the arguments is a term from the list below. For example, the term `r(min(X), max(X))` computes both the minimum and maximum binding for X.

**count**  
Count number of solutions. Same as `sum(1)`.

**sum**(`Expr`)  
Sum of `Expr` for all solutions.

**min**(`Expr`)  
Minimum of `Expr` for all solutions.

**min**(`Expr, Witness`)  
A term `min(Min, Witness)`, where Min is the minimal version of `Expr` over all solutions, and `Witness` is any other template applied to solutions that produced Min. If multiple solutions provide the same minimum, `Witness` corresponds to the first solution.

**max**(`Expr`)  
Maximum of `Expr` for all solutions.

**max**(`Expr, Witness`)  
As `min(Expr, Witness)`, but producing the maximum result.

**set**(`X`)  
An ordered set with all solutions for `X`.

**bag**(`X`)  
A list of all solutions for `X`.

**Acknowledgements**

*The development of this library was sponsored by SecuritEase, [http://www.securitease.com](http://www.securitease.com)*

\[nondet\]**aggregate**(`+Template, :Goal, -Result`)  
Aggregate bindings in `Goal` according to `Template`. The [aggregate/3](aggregate.html#aggregate/3) version performs [bagof/3](allsolutions.html#bagof/3) on `Goal`. As [bagof/3](allsolutions.html#bagof/3), it fails if `Goal` has no solutions and, on backtracking, produces a `Result` for each binding of the free variables of `Goal` that do not appear in `Template`. Use `Var^Goal` to avoid this grouping on `Var` or use [aggregate_all/3](aggregate.html#aggregate_all/3). For example, using `age(Person, Age)` facts:

```

?- aggregate(count, P^age(P, Age), Count).
```

counts the people for each Age.

\[nondet\]**aggregate**(`+Template, +Discriminator, :Goal, -Result`)  
Aggregate bindings in `Goal` according to `Template`. The [aggregate/4](aggregate.html#aggregate/4) version performs [setof/3](allsolutions.html#setof/3) on `Goal`.

\[semidet\]**aggregate_all**(`+Template, :Goal, -Result`)  
Aggregate bindings in `Goal` according to `Template`. The [aggregate_all/3](aggregate.html#aggregate_all/3) version performs [findall/3](allsolutions.html#findall/3) on `Goal`. Note that this predicate fails if `Template` contains one or more of `min(X)`, `max(X)`, `min(X,Witness)` or `max(X,Witness)` and `Goal` has no solutions, i.e., the minimum and maximum of an empty set is undefined.

The `Template` values `count`, `sum(X)`, `max(X)`, `min(X)`, `max(X,W)` and `min(X,W)` are processed incrementally rather than using [findall/3](allsolutions.html#findall/3) and run in constant memory.

See also  
[foldall/4](aggregate.html#foldall/4) to "fold" over all answers.

\[semidet\]**aggregate_all**(`+Template, +Discriminator, :Goal, -Result`)  
Aggregate bindings in `Goal` according to `Template`. The [aggregate_all/4](aggregate.html#aggregate_all/4) version performs [findall/3](allsolutions.html#findall/3) followed by [sort/2](builtinlist.html#sort/2) on `Goal`. See [aggregate_all/3](aggregate.html#aggregate_all/3) to understand why this predicate can fail.

\[det\]**foldall**(`:Folder, :Goal, +V0, -V`)  
Use `Folder` to fold `V0` to `V` using all answers of `Goal`. This predicate generates all answers for `Goal` and for each answer it calls `call(Folder,V0,V1)`. This predicate provides behaviour similar to [aggregate_all/3](aggregate.html#aggregate_all/3)-4, but operates in constant space and allows for custom aggregation (`Folder`) operators. The example below uses [plus/3](arith.html#plus/3) to realise `aggregate_all(sum(X), between(1,10,X), Sum)`.

```

?- foldall(plus(X), between(1,10,X), 0, Sum).
Sum = 55.
```

The implementation uses [nb_setarg/3](manipterm.html#nb_setarg/3) for non-backtrackable state updates.

See also  
[aggregate_all/3](aggregate.html#aggregate_all/3)-4, [foldl/4](apply.html#foldl/4)-7, [nb_setarg/3](manipterm.html#nb_setarg/3).

**foreach**(`:Generator, :Goal`)  
True when the conjunction of *instances* of `Goal` created from solutions for `Generator` is true. Except for term copying, this could be implemented as below.

```

foreach(Generator, Goal) :-
    findall(Goal, Generator, Goals),
    maplist(call, Goals).
```

The actual implementation does not copy `Goal`. It uses [findall/3](allsolutions.html#findall/3) to collect the values of the variables *shared* between `Generator` and `Goal`. For each solution it creates an instance of `Goal` that replaces the shared variables by their values. Only the subterms of `Goal` that contain a shared variable are rebuilt; all other parts of `Goal`, including its other variables, are the same in all instances. Here is an example:

```

?- foreach(between(1,4,X), dif(X,Y)), Y = 5.
Y = 5.
?- foreach(between(1,4,X), dif(X,Y)), Y = 3.
false.
```

Variables of `Generator` that do not appear in `Goal` are not copied by [findall/3](allsolutions.html#findall/3) either. If a solution refers to such a variable, the instance of `Goal` refers to the original variable. This makes it possible to constrain the elements of a list:

```

?- length(L, 3), foreach(nth1(I, L, E), E #= I*I).
L = [1, 4, 9].
```

The predicate [foreach/2](aggregate.html#foreach/2) is mostly used if `Goal` performs backtrackable destructive assignment on terms. Attributed variables (underlying constraints) are an example. Another example of a backtrackable data structure is in `library(hashtable)`. If we care only about the side effects (I/O, dynamic database, etc.) or the truth value of `Goal`, [forall/2](forall2.html#forall/2) is a faster and simpler alternative.

Variables that appear only in `Goal` are shared by all instances. If `Goal` instantiates them it will often fail as a variable cannot be instantiated to multiple values. It is possible to incrementally *grow* an argument:

```

?- foreach(between(1,4,X), member(X, L)).
L = [1,2,3,4|_].
```

Note that SWI-Prolog up to version 8.3.4 created copies of `Goal` using [copy_term/2](manipterm.html#copy_term/2) for each iteration. Up to version 11.1.1 it did not copy `Goal`, but bound and unbound the shared variables, which gave wrong answers if `Goal` unified a variable with a term holding a shared variable, and the copies made by [findall/3](allsolutions.html#findall/3) disconnected the variables of `Generator`.

\[det\]**free_variables**(`:Generator, +Template, +VarList0, -VarList`)  
Find free variables in bagof/setof template. In order to handle variables properly, we have to find all the universally quantified variables in the `Generator`. All variables as yet unbound are universally quantified, unless

1.  they occur in the template
2.  they are bound by X`^`P, [setof/3](allsolutions.html#setof/3), or [bagof/3](allsolutions.html#bagof/3)

`free_variables(Generator, Template, OldList, NewList)` finds this set using OldList as an accumulator.

author  
\- Richard O'Keefe\
- Jan Wielemaker (made some SWI-Prolog enhancements)

license  
Public domain (from DEC10 library).

To be done  
\- Distinguish between control-structures and data terms.\
- Exploit our built-in [term_variables/2](manipterm.html#term_variables/2) at some places?

\[semidet,multifile\]sandbox:**safe_meta**(`+Goal, -Called`)  
Declare the aggregate meta-calls safe. This cannot be proven due to the manipulations of the argument `Goal`.
