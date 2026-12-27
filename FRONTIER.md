# How frontier.jsonl works

One JSON object a line. Twenty rows, meant to make somebody who spent a life on this engine ask "How did you know that?"

| Field | Holds |
|---|---|
| `id` | short name |
| `kind` | craft: hands knew it. settled: known and in print, however old. disputed: two people contradict each other about the same thing. open: we searched for the answer and found none; `searched` says where. lost: absent from a modern textbook and from recent papers, both looked in. No row is lost today: three were called so and were not |
| `claim` | one plain sentence |
| `who`, `when` | the first person or team known to have said or found it, and the year |
| `how` | how they found out; usually a failure |
| `physics` | why it is so, in plain words |
| `sides` | disputed rows only: each side at its strongest, with its own source |
| `tried`, `stopped`, `settles` | open rows only: what was tried, what stopped it, what result would settle it |
| `model` | `{says: agrees, disagrees or cannot say, detail, file}`: what our own calculation says, naming the file |
| `pushed` | only where we took the question a step further: `{question, bet, table, found, file}`. The bet is committed before the sums |
| `source` | `{title, url, page, words}`: `words` are copied exactly from the page |
| `also` | further sources, same shape |
| `place` | where in the ride it belongs: inlet, inducer, impeller, volute, duct, valve, manifold, slot, tube down, turn, tube up, injector, groove, doublet, fire, throat, nozzle, plume; or outside |
| `story` | at most 45 words, for a visitor who has just stopped time at that place |
| `searched` | how far we looked for an earlier or contrary answer |
| `checked` | who opened the source and confirmed the words: filled in by the reviewer, not the finder |

Told as history. Nothing here may guide anybody to design, make, fuel or run an engine. No invented source, person or quotation. An empty field is better than a false one.
