# Old runs in under-filled boxes: do not use these results

TIP3P (−5.4) and SPC/E (−4.6), 1 ns per window, run in the cloud. The water boxes started too empty and the
pressure control did not work (see "Method for number 3" in [the models README](../../README.md)).
TIP3P still held an empty bubble at the end. Kept as a record only; the replacements are in `../outputs` and `../results`.

OPC (`outputs/opc`) is the cloud's last state, 0.55 ns per window, saved when the cloud run was stopped. Its density was normal from about
0.4 ns, but the same faulty pressure control was in use, so OPC was also started afresh.
