# The exact Rosenthal-type bound for mean-zero random variables and 3 < p < 4

By Dylan Ireland, December 2026. Not peer reviewed. Corrections are welcome: please open an issue.

The paper is on Hexagon: [hexagon:2612.07589](https://hexagonmath.org/2612.07589).

Add n independent random errors X_1, ..., X_n. Each of them is zero on average, but they can have different distributions, and
these can be lopsided. How large is the sum S?

The average of S^2 is easy. It is the sum B of the averages of the X_i^2. The average of |S|^p for a number p > 2 gives more
weight to rare large values, and there is no such formula. But H. P. Rosenthal proved in 1970 [1] that two numbers control it: B, and
the sum A of the averages of the |X_i|^p. The average of |S|^p is at most a constant times the larger one of A and B^(p/2). The
constant depends only on p.

Correction of December 30, 2026: the first version of this note called the range 3 < p < 4 new. It is not. Paata Ivanisvili proved it
first, in a [manuscript of October 2026](https://paatai.github.io/ai-proofs/rosenthal-3-4/rosenthal-exact-bound.pdf) [9]. The author
did not know that work.

The note in this repository, [paper.tex](paper.tex), finds the best constant for 2 < p <= 4. It is 1 + E|Z|^p, where Z is a
standard normal variable and E means the average. For p = 3.5 this is 3.1501. More exactly, the largest possible value of
E|S|^p for given A and B is

    A + B^(p/2) E|Z|^p.

In words: the worst case is a normal error plus one error that is very rare and very large.

## A small example

For p = 4 one can check the bound by hand, because E Z^4 = 3. Toss a fair coin n times, and count +1 for heads and -1 for tails.
Then A = n and B = n, and the bound is n + 3 n^2.

- For n = 2 the sum is 2, 0 or -2, with the probabilities 1/4, 1/2 and 1/4. The average of S^4 is 16/4 + 16/4 = 8, and the
  bound is 14.
- For n = 100 the average of S^4 is 29800, and the bound is 30100.

## What was known

| p | who | extremal case |
| --- | --- | --- |
| 2 < p <= 3 | I. S. Tyurin [2], I. Pinelis [3] | normal variable plus a rare large one |
| 3 < p < 4 | P. Ivanisvili [9]; found later and independently in this note | normal variable plus a rare large one |
| p = 4, 6, 8, ... | E. V. Bestsennaya and S. A. Utev [4] | centered Poisson variable (for p = 4 both are the same) |
| 4 < p < 5 | P. Ivanisvili [9] in two extreme cases; [companion paper](https://hexagonmath.org/2612.07607); X. Chen and others [10] | centered Poisson variable |
| p >= 5 | I. Pinelis [3] | centered Poisson variable |

If the X_i are also symmetric (X_i and -X_i have the same distribution), then the answer has been known for all p since 1997 [5, 6, 7].
In 2001 R. Ibragimov and Sh. Sharakhmetov conjectured [8] that for 2 < p < 4 the best constant is the same without this condition.
Ivanisvili completed the proof of this conjecture. The first proof in the note is nearly the same as the one in [9]. The second one is
different: it does not use Poisson variables, and it works for all 2 < p < 4.

## Two more statements in the note

1. The bound is also true for random vectors, in any dimension and in any Hilbert space, for all 2 < p <= 4. This is in [9], too.
2. There is a stronger form of the bound with one more independent error Y, whose size does not count in A and B. It is true for
   p <= 3, and Pinelis expected it for 3 < p < 4. Ivanisvili showed that it is false in general, and true if the characteristic
   function of Y is nonnegative [9]. Samuel Mausberg showed in a manuscript of December 15, 2026 that for 3 < p < 4 it is true for
   all A and B exactly if Y is symmetric [11]. The first versions of this note did not mention that work. The note gives a similar
   proof for symmetric random vectors Y in any Hilbert space, and has a short counterexample: for
   every p between 3 and 4 there is one in which Y has mean zero and only two values.

## The idea of the proof

For 2 < p < 4 the function |x|^p is a mixture, with positive weights, of the functions cos(tx) - 1 + t^2 x^2 / 2. So E|S|^p, A and the
moments of the normal variable are integrals over t, and it is enough to compare them for every single t. There the characteristic
functions of the X_i are multiplied, and everything follows from the fact that e^(-r) - 1 + r grows with r. The note does this in two ways.
The first way replaces S by a Poisson mixture before the comparison, which is a known trick for p >= 3 and makes the rest one line
long. The second way compares directly and needs an inequality for two cosines.

## Check it

    python3 verify.py
    python3 second_check.py

They need Python 3.8 or later and no other packages, and each one takes about ten seconds. The last line has to be CONFIRMED. The first
program knows only the statements. It tests them on 36000 random families of variables and of vectors in the plane, with all
outcomes enumerated, shows that the bound is nearly reached, and checks one counterexample for p = 7/2 with exact fractions. The second program shares no
code with the first one. It tests every step of the proofs. That the results
hold for all random variables rests on the proofs.

How the work was made is stated in the Acknowledgments of the note.

## References

1. H. P. Rosenthal, [On the subspaces of L^p (p > 2) spanned by sequences of independent random
   variables](https://doi.org/10.1007/BF02771562), Israel J. Math. 8 (1970), 273-303.
2. I. S. Tyurin, [Some optimal bounds in the central limit theorem using zero biasing](https://doi.org/10.1016/j.spl.2011.11.010),
   Statist. Probab. Lett. 82 (2012), 514-518.
3. I. Pinelis, [Exact Rosenthal-type bounds](https://arxiv.org/abs/1304.4609v5), Ann. Probab. 43 (2015), 2511-2544.
4. E. V. Bestsennaya and S. A. Utev, [Supremum of an even moment of sums of independent random
   variables](https://doi.org/10.1007/BF00970172), Siberian Math. J. 32 (1991), 139-141.
5. S. A. Utev, Extremal problems in moment inequalities (Russian), Trudy Inst. Mat. 5, Novosibirsk, 1985, 56-75.
6. R. Ibragimov and Sh. Sharakhmetov, [On an exact constant for the Rosenthal
   inequality](https://doi.org/10.1137/S0040585X97976155), Theory Probab. Appl. 42 (1998), 294-302.
7. T. Figiel, P. Hitczenko, W. B. Johnson, G. Schechtman and J. Zinn, [Extremal properties of Rademacher functions with applications
   to the Khintchine and Rosenthal inequalities](https://doi.org/10.1090/S0002-9947-97-01789-3), Trans. Amer. Math. Soc. 349 (1997),
   997-1027.
8. R. Ibragimov and Sh. Sharakhmetov, [The exact constant in the Rosenthal inequality for random variables with mean
   zero](https://doi.org/10.1137/S0040585X97978762), Theory Probab. Appl. 46 (2002), 127-132.
9. P. Ivanisvili, [The exact Rosenthal bound for independent zero-mean summands when 3 <= p <= 4, and in the two extreme regimes when
   4 < p < 5](https://paatai.github.io/ai-proofs/rosenthal-3-4/rosenthal-exact-bound.pdf), manuscript, October 27, 2026.
10. X. Chen, H. Hu, Y. Hu, J. Li, W. Wang and L. Yang, [The completion of the exact Rosenthal bound and the transition at the fourth
    moment](https://arxiv.org/abs/2612.42521), arXiv:2612.42521, December 26, 2026.
11. S. Mausberg, [A symmetric shift in the exact Rosenthal
    bound](https://github.com/SamMausberg/arithmetic-reconstruction/blob/v2026.12.15/manuscript/chapters/moments23.tex), chapter of
    "Arithmetic reconstruction", manuscript, December 15, 2026.

## License and citation

Programs: MIT License. Note and text: CC BY 4.0. See [LICENSE](LICENSE) and [LICENSE-TEXT.md](LICENSE-TEXT.md). To cite this
work, use [CITATION.cff](CITATION.cff) or the "Cite this repository" button on GitHub.
