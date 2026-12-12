
## 7.12 Automatic tabling

Deciding which predicates to table, and in which mode, is not easy. Tabling too few predicates leaves loops; tabling too many costs time and memory, notably if a tabled predicate is called with many different arguments. Library `library(prolog_auto_table)` provides two tools for this.

The directive [auto_table/0](prologautotable.html#auto_table/0) is compatible with XSB. Placed anywhere in a file, it makes the system table enough predicates of the file to ensure that every cycle in the static call graph of the file contains a tabled predicate. The analysis uses library `library(prolog_call_cycles)` to find the strongly connected components of the call graph. For each component, it selects the set of predicates that breaks all its cycles with the lowest estimated number of tabled variants. This estimate is based on how the predicates are called inside the component: arguments that are passed on from the head, fresh variables and ground terms create few variants, while terms built from data, such as accumulators, create many. Like XSB, predicates called through [tnot/1](tabling-preds.html#tnot/1) are also tabled. Predicates that are already tabled, for example by a [table/1](tabling-preds.html#table/1) directive, are respected. The analysis reports *left recursion*: recursion where no call to a non-built-in predicate or built-in predicate with side effects precedes the recursive call and the recursive call may be a variant of the calling goal. Calls that have an argument that is guaranteed to differ from the head, such as a proper subterm of a head argument (i.e., it consumes input), a term with a different principal functor or `N-1` computed from a head argument `N`, are not left recursive. Under SLD resolution, left recursion loops regardless of the data. If a tabled predicate is part of a recursive component that contains a call that can be pruned by a cut, [auto_table/0](prologautotable.html#auto_table/0) prints a warning, because a cut that prunes a call to an incomplete table raises an error (see [section 7.4](tnotpure.html#sec:7.4)).

A tabled goal that waits for an incomplete table cannot do so through [findall/3](allsolutions.html#findall/3), the other predicates that collect all solutions, [aggregate_all/3](aggregate.html#aggregate_all/3) or a predicate defined in C (see [shift/1](delcont.html#shift/1)). If a recursive component contains such a call, nothing in it is tabled and [auto_table/0](prologautotable.html#auto_table/0) prints a warning, unless the call passes a proper subterm or a computed value of the head. In that case the recursion through it is assumed to terminate.

Like XSB, a directly recursive predicate is not tabled if the recursive call passes a proper subterm of an argument that is declared as input (`+` or `++`). Modes are declared using [mode/1](dynamic.html#mode/1) or using [PlDoc mode declarations](https://www.swi-prolog.org/pldoc/man?section=modes), as below. The XSB dialect maps XSB `:- mode` declarations to [mode/1](dynamic.html#mode/1). The option `structural(true)` of [auto_table/1](prologautotable.html#auto_table/1) assumes termination for any such recursion.

```

%!  len(+List, -Length) is det.

len([], 0).
len([_|T], N) :- len(T, N0), N is N0+1.
```

```

:- auto_table.

conn(X, Y) :- conn(X, Z), edge(Z, Y).
conn(X, Y) :- edge(X, Y).
```

```

?- [conn].
% auto_table: tabling user:conn/2 (breaks left recursion
%   user:conn/2 -> user:conn/2 at /home/jan/conn.pl:3)
```

The predicate [auto_table_analysis/3](prologautotable.html#auto_table_analysis/3) performs the same analysis without tabling anything. If XPCE is available, `call_graph_view(file(File))` shows the recursion of `File` graphically: each strongly connected component is a cluster, left recursion is red and the predicates that [auto_table/0](prologautotable.html#auto_table/0) would table are coloured. `call_graph_view(PI)` shows the call graph around a predicate. Besides a file or module, it accepts a goal, in which case it analyses the predicates reachable from the goal. These may be restricted to given files or modules, for example to find what must be tabled to run [`main/0`](main.html#main/0) of a loaded project, ignoring the libraries it uses:

```

?- auto_table_analysis(goal(main), Analysis, [module(user)]).
```

The static analysis is conservative and cannot see recursion that runs through meta-calls whose goal is only known at runtime, or through the data interpreted by a meta-interpreter. The predicate [auto_table_learn/3](prologautotable.html#auto_table_learn/3) learns the tabling from running one or more goals. It first runs the goals while observing the candidate predicates: a call that is a variant of an ancestor call is recorded as a loop and fails. The observed loops determine the predicates that must be tabled. Next, it searches for the best *configuration*, which maps each candidate to variant tabling, subsumptive tabling (see [section 7.5](tabling-subsumptive.html#sec:7.5)) or no tabling. It does so by running the goals with fresh tables for each configuration it tries, measuring CPU time and table space and verifying that the goals produce the same answers. The search starts with the predicates that are already tabled, so it can also be used to find predicates whose tabling is not needed. The result includes statistics on the number of call variants per argument, which reveals arguments that cause many tables, such as accumulators. Loops that run through [findall/3](allsolutions.html#findall/3), [aggregate_all/3](aggregate.html#aggregate_all/3) or a predicate defined in C are reported separately and their predicates are not tabled (see [shift/1](delcont.html#shift/1)). If the first configuration fails, the search continues from the original tabling of the program.

```

?- auto_table_learn(q, [modules([tc])]).
...
% Configurations tried (CPU time, table space, tables):
%   initial: 0.035 sec, 4,035,488 bytes, 153 tables
%   untable_all([tc:u/1,tc:v/1]): 0.033 sec, 3,986,656 bytes, 151 tables
%   untable(tc:tc/2): time_limit_exceeded
%   mode(tc:tc/2,subsumptive): 0.019 sec, 1,915,720 bytes, 1 tables
% Best configuration:
%   :- table tc:tc/2 as subsumptive.
```

Note that the learning mode modifies the tabling of the program while it runs and restores it afterwards. Programs that change their own tabling using [table/1](tabling-preds.html#table/1) or [untable/1](tabling-preds.html#untable/1) may interfere with this.
