# Capped delegation of votes is better for the majority than free delegation

By Dylan Ireland, December 2026. Not peer reviewed. Corrections are welcome: please open an issue.

What happens if people who do not want to vote give their votes to people who do? In 2021 H. Gersbach,
A. Mamageishvili and M. Schneider studied a simple model of this [1]. They conjectured that a limit on the
number of votes that one voter can collect is good for the majority. The paper in this repository,
[paper.tex](paper.tex), proves the conjecture.

The paper is on Hexagon: [hexagon:2612.10478](https://hexagonmath.org/2612.10478).

## The rules

Some voters decide between two alternatives, A and B. Everybody begins with one vote. Then m more votes are
handed over, one after the other, by people who do not know what the voters think. So each of these votes
goes to a voter who is drawn at random.

- Without a limit, a voter can collect any number of votes.
- With a cap c, a voter who has c votes gets no more. If such a voter is drawn, somebody else is drawn
  instead. When all voters have c votes, the remaining votes are lost.

In the end the side with more votes wins, and a fair coin decides a tie.

An example: two voters are for A, one voter is for B, and two votes are handed over. Without a limit the
B-voter gets both votes with probability 1/9, and then B wins with 3 to 2 votes. So A wins with probability
8/9. With the cap 2 nobody can get both votes, and A wins for certain. Here are the probabilities that A wins
for other numbers of votes:

| votes handed over | 1 | 2 | 3 | 4 | 5 |
| --- | --- | --- | --- | --- | --- |
| no limit | 5/6 | 8/9 | 23/27 | 8/9 | 212/243 |
| cap 4 | 5/6 | 8/9 | 23/27 | 8/9 | 145/162 |
| cap 3 | 5/6 | 8/9 | 47/54 | 1 | 1 |
| cap 2 | 5/6 | 1 | 1 | 1 | 1 |

## The question and the answer

Suppose that every voter is for A with a probability above one half. Then A is more likely to win. Votes that
are handed over at random make this less likely, with or without a cap, as was shown in [1]. The conjecture
says that the cap makes the harm smaller:

    probability that A wins with a cap  >=  probability that A wins without a cap

This is true for every number of votes, for every cap, and for every number of voters, also if this number is
itself random. The paper shows more. For any fixed numbers of voters on the two sides, a cap never harms the
larger side, and there is an exact condition that says when it helps.

The numbers in [1] and [2] were computed with formulas for simpler rules, which limit only the total number of
votes of each side. For those rules the answer is easy, and they show only a small part of the effect. In the
example of [1], with 20 voters on the average and 10 votes that are handed over, a cap of 2 makes up for about half
of what the majority loses.

## The idea of the proof

Change the rule for one vote at a time. This vote matters only if the two sides are otherwise about equally
strong. A cap takes the vote away from the voters who have reached the cap. If the two sides have about the
same number of votes, then the voters of the smaller side have more votes on the average, so more of them have
reached the cap, in proportion. To prove that this is so, let the votes arrive at random times. Then the voters
no longer influence each other, and known inequalities for sums of independent random numbers can be used.

## Check it

    python3 verify.py

This needs Python 3.8 or later and no other packages, and it takes about ten seconds. The last line has to be
CONFIRMED. The program knows only the rules. It follows them through all possible courses for up to 8 voters
and 10 votes, for every cap, with exact fractions, and tests the theorem, the condition and both tables of the
paper.

    python3 second_check.py

This takes a few seconds more. It shares no code with the first program, counts in another way, goes up to 11
voters and 16 votes, and tests the steps of the proof. Both programs run on GitHub after every change.

The programs only cover small cases. That the statement holds for all numbers rests on the proof, which does
not use them.

## What is open

Is a smaller cap always at least as good for the majority as a larger one? In all cases that were computed it
is, but there is no proof.

## Earlier work

- Gersbach, Mamageishvili and Schneider [1] introduced the model, proved that delegation at random helps the
  side that is less likely to win, and made the conjecture. It is also in the thesis of Schneider [2]. A
  version without proofs was published in 2023 [3].
- Gersbach, Schneider and Shahkar [4] study what happens if the voters have different numbers of votes from the
  beginning.

How the work was made is stated in the Acknowledgments of the paper.

1. H. Gersbach, A. Mamageishvili and M. Schneider, [Vote delegation with unknown
   preferences](https://arxiv.org/abs/2102.08835v3), preprint, version 3, 23 October 2021.
2. M. Schneider, [Vote Delegation and Staking on Blockchains](https://doi.org/10.3929/ethz-b-000622102),
   doctoral thesis, ETH Zurich, 2023, Chapter 3.
3. H. Gersbach, A. Mamageishvili and M. Schneider, [On the impact of vote
   delegation](https://doi.org/10.1007/978-3-031-18679-0_3), in: *Mathematical Research for Blockchain Economy
   (MARBLE 2022)*, Springer, 2023, 47-57.
4. H. Gersbach, M. Schneider and P. Shahkar, [Effects of vote delegation in blockchains: who
   wins?](https://arxiv.org/abs/2408.05410), preprint, 2024.

The paper has the full list of references.

## License and citation

Programs: MIT License. Paper and text: CC BY 4.0. See [LICENSE](LICENSE) and
[LICENSE-TEXT.md](LICENSE-TEXT.md). To cite this work, use [CITATION.cff](CITATION.cff) or the "Cite this
repository" button on GitHub.
