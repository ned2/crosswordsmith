
## 7.4 Tabling for impure programs

Tabling guarantees logically correct results and termination provided the computation only involves terms of bounded size on *pure* Prolog programs, i.e., Prolog programs without side effects or pruning of choice points (cut, [-\>/2](control.html#-%3E/2), etc.). Notably pruning choice points of an incomplete tabled goal may cause an incomplete table and thus cause subsequent queries for the same goal to return an incomplete set of answers. The current SWI-Prolog implementation provides several mechanisms to improve on this situation.

- *Dynamic Strongly Connected Components (SCC)*\
  Tabled goals are *completed* as soon as possible. Each fresh tabled goal creates a scheduling component which the system attempts to solve immediately. If a subgoal of the fresh goal refers to an incomplete tabled goal the scheduling components for both goals are merged such that the related goals are completed together. Dynamic rather than static determination of strongly connected components guarantees that the components are minimal because only actually reached code needs to be considered rather than maximally reachable code.

  Minimal SCCs imply that goals are completed as early as possible. This implies that tabled goals may be embedded in e.g., [findall/3](allsolutions.html#findall/3) or be used as a condition as long as there is no dependency (*loop*) with goals outside the [findall/3](allsolutions.html#findall/3) or condition. For example, the code below raises an `existence_error` for [reset/3](delcont.html#reset/3) when called as `p(X)` because the argument of [findall/3](allsolutions.html#findall/3) calls a *variant* of the goal that initiated the findall goal. This goal must wait for the incomplete table of `p(X)`, which is not possible inside [findall/3](allsolutions.html#findall/3) (see [shift/1](delcont.html#shift/1)). A call `p(1)` however is ok as `p(1)` is not a variant of `p(X)`. The same applies to the other predicates that collect all solutions, [aggregate_all/3](aggregate.html#aggregate_all/3), [foldall/4](aggregate.html#foldall/4) and predicates defined in C that call Prolog, such as [with_output_to/2](IO.html#with_output_to/2).

  ```

  p(X) :-
      findall(Y, p(Y), Ys),
      ...
  ```

- *Early completion*\
  Ground goals, i.e., goals without variables, are subject to early completion. This implies they are considered completed after the first solution.

- *Cuts over incomplete tables raise an error*\
  A cut that prunes a call to an incomplete table, i.e., a call to a tabled goal that is part of the same scheduling component, raises a permission error. This applies to a cut in the clause as well as to the cut of [-\>/2](control.html#-%3E/2) and [\\/1](control.html#\+/1). The call to the incomplete table is suspended and the remainder of the clause is executed for each new answer. The cut can thus not prune the alternatives of the call and its result is undefined. As XSB, the error is raised when the cut is executed. A cut after a call to a complete table is allowed, except in a predicate tabled as `monotonic`: there, calls to monotonic dynamic and tabled predicates are suspended as well, so they can be resumed on new answers. For example, calling `p(X)` below raises the error `permission_error(cut, incomplete_table, ``p/1)`.

  ```

  :- table p/1, q/1.

  p(X) :- q(X), !.

  q(1).
  q(X) :- p(Y), X is Y+1, X < 5.
  ```
