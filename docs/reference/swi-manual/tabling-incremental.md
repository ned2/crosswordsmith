
## 7.7 Incremental tabling

Incremental tabling maintains the consistency of a set of tabled predicates that depend on a set of dynamic predicates. Both the tabled and dynamic predicates must have the property `incremental` set. See [dynamic/1](dynamic.html#dynamic/1) and [table/1](tabling-preds.html#table/1).

Incremental tabling causes the engine to connect the *answer tries* and incremental dynamic predicates in an *Incremental Dependency Graph* (IDG). Modifications ([asserta/1](db.html#asserta/1), [retract/1](db.html#retract/1), [retractall/1](db.html#retractall/1) and friends) of an incremental dynamic predicate mark all depending tables as invalid. Subsequent usage of these tables forces re-evaluation.

Re-evaluation of invalidated tables happens on demand, i.e., on access to an invalid table. First the dependency graph of invalid tables that lead to dynamic predicates is established. Next, tables are re-evaluated in *bottom-up* order. For each re-evaluated table the system determines whether the new table has changed. If the table has not changed, this event is propagated to the *affected* nodes of the IDG and no further re-evaluation may be needed. Consider the following program:

```

:- table (p/1, q/1) as incremental.
:- dynamic([d/1], [incremental(true)]).

p(X) :- q(X).
q(X) :- d(X), X < 10.

d(1).
```

Executing this program creates tables for `X=1` for p/1 and q/1 . After calling `assert(d(100))` the tables for p/1 and q/1 have an *invalid count* of `1`. Re-running `p(X)` first re-evaluates q/1 (bottom-up) which results to the same table as `X=100` does not lead to a new answer. Re-evaluation clears the invalid count for q/1 and, because the q/1 tables is not changed, decrements the invalid count of affected tables. This sets the *invalid count* for p/1 to zero, completing the re-evaluation.

Note that invalidating and re-evaluation is done at the level of tables. Notably asserting a clause invalidates all affected tables and may lead to re-evaluating of all these tables. Incremental tabling automates manual abolishing of invalid tables in a changing world and avoids unnecessary re-evaluation if indirectly affected tables prove unaffected because the answer set of dependent tables is unaffected by the change. This is the same policy as implemented in XSB [Swift, 2014](Bibliography.html#DBLP:journals/tplp/Swift14). Future versions may implement a more fine grained approach.

### 7.7.1 Incremental tabling and threads

Updates of an incremental or monotonic dynamic predicate that is shared between threads (i.e., not [thread_local/1](threadcom.html#thread_local/1)) also update the dependent *private* tables of other threads. The system logs these updates. A thread applies the updates of other threads to its own tables when it starts a tabled query to an incremental or monotonic tabled predicate from outside a tabled evaluation, in the same way as the thread that made the update. For example, an assert on a monotonic dynamic predicate propagates new answers to the eager monotonic tables (see [section 7.8](tabling-monotonic.html#sec:7.8)). An evaluation of a tabled goal thus uses tables that are consistent with the database at the start of the evaluation. The number of logged updates is limited by the Prolog flag [table_update_log_size](flags.html#flag:table_update_log_size). A thread that falls further behind invalidates all its tables that depend on incremental or monotonic dynamic predicates. If a transaction (see [transaction/1](db.html#transaction/1)) commits many updates to the same predicate, these are logged as a single update that invalidates all tables of other threads that depend on the predicate. Wrapping a large number of updates in a transaction thus reduces the work for other threads.

**sync_incremental_tables**  
Apply the updates that other threads made to shared incremental and monotonic dynamic predicates to the private tables of this thread. This is done automatically before starting a tabled query. This predicate allows the application to choose the moment. It does nothing when called during the evaluation of a tabled goal.

Updates made by another thread inside a transaction (see [transaction/1](db.html#transaction/1)) become visible when the transaction commits and are then logged as the other updates. Inside a transaction, a thread only sees the database as it was when the transaction started. Therefore, it applies only the updates of other threads that were made before the transaction started. The remaining updates are applied after the transaction completes or when the constraint of [transaction/3](db.html#transaction/3) is executed, which sees the current database. Inside a transaction, an assert of another thread on a monotonic dynamic predicate invalidates the dependent tables rather than propagating new answers, as new monotonic answers are removed if the transaction is rolled back.

*Shared* incremental and monotonic tables (see [section 7.9](tabling-shared.html#sec:7.9)) reflect the database outside transactions. Updates inside a transaction do not affect them. When the transaction commits, the shared tables that depend on the committed updates are invalidated. Inside a transaction, a tabled query to a shared incremental or monotonic tabled predicate uses a *private* table, which is consistent with the database seen by the transaction. If a thread updates the database while another thread evaluates a shared incremental table that depends on the update, the evaluation completes and the table is invalidated. The next query re-evaluates it. For a shared eager monotonic table, the evaluating thread adds the answers that the update propagates after the evaluation completes.
