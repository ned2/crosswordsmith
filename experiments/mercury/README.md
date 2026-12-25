# Mercury spike

Plan: [`docs/plans/mercury-spike.md`](../../docs/plans/mercury-spike.md).
Findings: [`docs/research/mercury-spike-2026.md`](../../docs/research/mercury-spike-2026.md).

```sh
export PATH=$HOME/src/mercury/current/bin:$PATH
tasks/oracle.sh                      # record oracle/check.expected from the shipped Prolog
./build.sh                           # build every Mercury version into bin/
./check.sh bin/m1p ...               # compare results and path digests with the oracle
./bench.py out.csv 7 P0,P0-O,m2      # interleaved timing on tasks/bench.txt
```

`tasks/gen_tasks.py` documents the task format's fields; `prolog/p0.pl` runs a task file on
the unmodified engine. Tasks that hit the unbounded order check in `has_legal_order/2` are
left out of `check.txt`.
