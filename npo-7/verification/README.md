# Verification of maximum adjacency rank at five and six negative eigenvalues

The main manuscript is adjacency-rank.pdf, with self-contained LaTeX source in adjacency-rank.tex. All graphs are finite, simple and undirected. The result is a computer-assisted proof. The mathematical reductions are in the manuscript. Reproduction requires re-running the finite parts or implementing those reductions independently.

## Starting points

Use Python 3.10 or later and 64-bit GNU C++17 with signed 128-bit integers. The Python scripts use the standard library. Run the following commands in the extracted verification directory. No network access or external graph data are needed.

    python audit_data.py
    python verify.py moment
    python verify.py all

The first command checks SHA-256 digests, all stored graph inputs, the two lower-bound examples, and the indices and results recorded in the six large-class transcripts. It recomputes determinants and inertias with a separate symmetric fraction-free implementation. The second checks the fourth-moment scalar inequalities with rational arithmetic. The last one includes those checks and repeats the full graph enumeration and extension searches in a temporary copy. Allow substantial time for a full run, potentially several hours or more on a single CPU. A nonzero exit status signals a failed check. A surviving selection must be investigated even if it only passes necessary conditions.

To choose a different compiler executable use the optional --compiler argument. The script compiles with -std=c++17 -O3 -march=native. Text files are UTF-8. To typeset the manuscript use two passes of LaTeX with the standard AMS, geometry, booktabs, xcolor and hyperref packages, or use Tectonic. The PDF was typeset with Tectonic.

## Stages

Individual stages may be selected with python verify.py followed by one or more of these names. A stage on its own may use the supplied lists. The full run includes regeneration and comparison.

| Stage | Scope |
| --- | --- |
| records | Verify hashes and all six large-class transcripts. |
| examples | Check W(6), W(7), core and link inputs, the determinant split and the inner minima using independent Python integer arithmetic. |
| moment | Check the four scalar minima and fourth-moment lower bound. |
| bounds | Check table sizes in the original extension runs, including the order-19 and special order-18 inputs. |
| previous | Verify the order-22 calculation from the empty graph. |
| high | Generate all possible ordinary links of orders 20 and 21, test them at order 29 and compare their switching classes to S20.txt and S21.txt. |
| inner19 | Generate the 3,000 signed classes of ordinary order 19 and compare against S19.txt. |
| inner18 | Generate all classes for inner minima 2 and 6, compare with the two supplied lists, and exclude minima 7 through 10. |
| generate | Regenerate all determinant-at-least-eight classes for inner minima 3, 4 and 5. Compare with the stored lists and audit the determinant thresholds. |
| odd | Exclude maximum unbalanced counts 21 and 22, then 20 and 19. |
| links | Test order-19 links with nine further vertices, then order-18 links of inner minima 2 and 6 with ten further vertices. |
| large | Test the six determinant-filtered batches of order-18 links at graph order 29. |
| coupled | Regenerate labelled cores from the order-11 and order-12 census. Run the three-group test followed by the two-group test and common-neighbour extension. |

The program order in verify.py is a convenient order for computing the required facts. The logical dependency order is in the manuscript. In particular the order-19 balanced-count test uses the prior exclusion of unbalanced counts above 20. The last coupled test uses both the earlier three-group exclusion and the conclusion of the large-class searches.

## Files and exact arithmetic

The previous directory contains the order-22 proof program and transcript. The local directory generates graphs with at most four nonpositive eigenvalues by ordinary graph isomorphism. The programs in six and sixsearch generate and test larger links. The additional output routines in the order-20 and order-21 census export its ordinary graph lists for comparison up to switching. The code in closeinner, closetheory and close supplies the remaining special cases. The finalinner directory contains the determinant census, the complete determinant threshold lists, and both small-determinant calculations.

A line in a graph list gives ordinary adjacency row masks in decimal, with vertex zero represented by the least significant bit. A signed class is represented by one ordinary graph. Adjoin an extra apex with all entries positive to its sign matrix J-2A. Graphs are compared up to relabelling and switching by normalizing at candidate apices and verifying explicit isomorphisms. Different orders of enumeration can change intermediate counts and timings.

The finalinner files named Gs_min8_0.txt use s equal to 3, 4 or 5. Their disjoint partitions are the Gs_min16_0.txt files in the same directory and the mids.txt files in large. The last zero denotes no limit on the number of eligible inner bases. The partition is checked by both determinants and row identities. The following are commands for the six large batches after compiling the indicated source files in large. Paths assume the current directory is large.

    ./p2 19 ../finalinner/G3_min16_0.txt 10
    ./p2 19 ../finalinner/G4_min16_0.txt 10
    ./p2 19 ../finalinner/G5_min16_0.txt 10
    ./p3 19 mid3.txt 10
    ./p4 19 mid4.txt 10
    ./p4 19 mid5.txt 10

Optional final arguments give a zero-based start and an exclusive end. The ordinal in the status lines is the absolute number of input rows reached, including any skipped prefix. The depth histogram on the last line only covers processed rows. The first integer of each status line counts strong pairs and the second gives the size of the pooled partner array when that method is used. The other four diagnostics measure intermediate work. Timings play no role in the decisions.

| Inner minimum | Classes with 8 ≤ D < 16 | Classes with D ≥ 16 |
| --- | ---: | ---: |
| 3 | 2,861 | 155 |
| 4 | 12,506 | 1,746 |
| 5 | 1,176 | 570 |
| Total classes | 16,543 | 2,471 |

The large directory preserves the original sources used for high3, high4 and high5 as run-p2.cpp and for mid3 as run-p3.cpp. The p2.cpp and p3.cpp files used by verify.py add input validation, explicit bounds and wider array offsets with the same search rules. The p4.cpp variant used for mid4 and mid5 groups the dot product into five-coordinate blocks. The transcript checker and bounds.cpp check the narrower offsets and marking counters for the original versions. Some other reference programs have added input checks, output guards or additional logging compared with the recorded sessions. All included checks use exact integer or rational comparisons.

## What constitutes a verification

A successful run covers the graph inputs, the generation of all required classes and their exclusion. A checksum or a correct inertia for every stored graph alone cannot establish that the lists are exhaustive. In particular, audit_data.py is a consistency check. It is useful before a full replay and can be inspected without reading C++. Independent mathematical review and implementation are recommended before publication.

