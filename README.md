# Deferred Containers and Related Extremal Problems

Five research preprints by Jialin He. Manuscript revision date: 1 December 2026.
These are working preprints, not peer-reviewed publications. The statements below
distinguish the proved ranges from the questions that remain open.

| No. | Manuscript | Pages |
|---|---|---:|
| 1 | [Four-Cycle-Free Subgraphs of Dense Random Graphs](Four-Cycle-Free_Subgraphs_of_Dense_Random_Graphs.pdf) | 24 |
| 2 | [Edge Colourings without Monochromatic Four-Cycles](Edge_Colourings_without_Monochromatic_Four-Cycles.pdf) | 21 |
| 3 | [Extremal and Random Hypergraphs without Generalized Four-Cycles](Extremal_and_Random_Hypergraphs_without_Generalized_Four-Cycles.pdf) | 18 |
| 4 | [Counting Graphs with Few Four-Cycles](Counting_Graphs_with_Few_Four-Cycles.pdf) | 19 |
| 5 | [Sidon Sets in Random Hosts with Random Weights](Sidon_Sets_in_Random_Hosts_with_Random_Weights.pdf) | 17 |

## Results and scope

1. **Four-cycle-free subgraphs of dense random graphs.** The leading maximum-size
   constant is determined for fixed edge densities at least 0.444, including the
   full linear phase and an adjacent nonlinear phase. The paper also gives
   structural and weighted counting results. This addresses a density range of
   the problem of Babai, Simonovits and Spencer; it does not settle all densities.

2. **Edge colourings without monochromatic four-cycles.** Sharp leading
   exponential counts and stability are proved for three and four colours.
   Further results concern additional colours of sufficiently small weight and
   complete blow-ups with arbitrary part sizes. Global optimization over
   arbitrary hosts with five equally weighted colours remains open.

3. **Generalized four-cycles in three-uniform hypergraphs.** Building on Zhang's
   deterministic bound, the paper gives equality and stability refinements and
   the random-host threshold for attaining that bound asymptotically. At the
   critical scale, the explicit optimum is proved for a specified class of
   pair-disjoint nine- and ten-edge blocks in the stated parameter range; the
   unrestricted critical extremum remains open. Its proof uses discharging and
   random matching arguments, rather than a new deferred-container theorem.

4. **Graphs with few four-cycles.** The leading counting constant is 1/2 when
   the number of four-cycles is o(n^2/(ln n)^5). Further applications concern
   weakly geodetic graphs and independently sampled forbidden copies, including
   planting results in explicit ranges. The logarithmic power-four threshold
   proposed by Balogh and Li is not resolved. Yang's zero-cycle enumeration and
   matching inequality are cited inputs.

5. **Sidon sets in random hosts with random weights.** Explicit leading
   constants are given for fixed positive host density, typical log partition
   functions and independent rewards satisfying a stated tail condition.
   The paper uses Yang's deferred partitions and known modular constructions.
   It does not re-claim Yang's deterministic enumeration. Densities tending to
   zero and some exact heavy-tail constants remain open.

## Author

Jialin He  
School of Mathematical Sciences, Key Laboratory of MEA, Shanghai Key Laboratory
of PMMP, and Nantong Institute for Applied Mathematics and Artificial Intelligence,
East China Normal University, Shanghai 200241, China.  
Email: jlhe@math.ecnu.edu.cn

Jialin He is supported in part by the National Natural Science Foundation of
China (Grant No. 12601663) and the Science and Technology Commission of Shanghai
Municipality (Grant No. 22DZ2229014).

## Computational certificates

The `certificates/` directory contains the five scripts cited in the first two
manuscripts. Run them with Python 3, without the `-O` option so that assertions
remain active. `Five_Colour_Weighted_Certificate.py` requires NumPy; the other
four use the Python standard library. These finite certificates check specified
computations, not the full proofs.

## Version record

`SHA256SUMS` identifies the exact PDF, README and certificate bytes in this
snapshot. GitHub commit history and any published release record the public
version. The manuscript revision date is not a claim about first discovery or
an independent certification of academic priority.
