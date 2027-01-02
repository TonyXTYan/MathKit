# How a small network reads a digit

The [lab](https://tonyxtyan.github.io/MathKit/lab/digits/) shows every number of a small neural network while it reads a digit that you draw.
This guide says what the numbers are, how your drawing is prepared, how the network learns, and what was checked.
[The guide of the networks themselves](digit-classifier-depth.md) has their training, their versions in other languages and their accuracy in full.

## From a drawing to ten shares

The network gets 64 numbers $x_1, \dots, x_{64}$ between 0 and 1: how much ink each cell of an 8 by 8 grid has. It doesn't know which
cells are neighbours, so the lab also draws them in one line.

Each of the 20 hidden neurons has a weight $w_{jk}$ for every cell and a bias $b_j$. It multiplies, adds, and passes its sum on if that is
above nought:

```math
z_j = b_j + \sum_{k=1}^{64} w_{jk} x_k, \qquad h_j = \max(0, z_j)
```

Each of the ten answers does the same with what the hidden neurons pass on, and the softmax turns the ten scores $s_i$ into shares $p_i$ that add up to one:

```math
s_i = c_i + \sum_{j=1}^{20} v_{ij} h_j, \qquad p_i = \frac{e^{s_i}}{\sum_{m=0}^{9} e^{s_m}}
```

That is $64 \times 20 + 20 + 20 \times 10 + 10 = 1510$ weights and biases in all. The network without a hidden layer has $64 \times 10 + 10 = 650$: each answer
weighs the 64 cells itself, and its map shows where it wants ink.

**Every number on the way is a real one.** While the digit goes through, the lab shows each sum after its first $n$ parts. For the last
part it turns the scores up from nought, as softmax of $\beta s$ with $\beta$ from 0 to 1, so the shares begin equal and end as they are. That
$\beta$ is the lab's way to show the softmax, and no part of the network.

## Why the drawing is prepared

The networks learned from [Optical Recognition of Handwritten Digits](https://doi.org/10.24432/C50P49), scans that a program of NIST had
prepared. Its [report](https://nvlpubs.nist.gov/nistpubs/Legacy/IR/nistir5469.pdf), in section 9.2.2.3 and the one after it, says what it did:

1. It put a box round the ink and scaled the box to 20 by 32 dots, whatever its shape was.
2. It thinned a character with very much ink, and thickened one with very little.
3. It took out the slant.

Then the black dots were counted in blocks of 4 by 4, so a cell has a whole number from 0 to 16, and $x$ is that over 16.
[`scanDots`](../js/probability/ink.js) does the same with your drawing.

Two things in it are this kit's own. The report gives no numbers for "very much" and "very little": here they are 368 and 260 dots, between
which nine in ten of the test scans lie. And the part of the report that says how the slant was measured was not read, so here the leftmost dot of the lowest row is brought under
the leftmost dot of the highest.

It makes a great difference. The tests write 330 digits with a made-up pen, larger and smaller, leaning and wavering, and ask the network with a hidden layer. Of
the drawings as they stand it reads 18%, and of the prepared ones 92%. **Those are made-up strokes and not people's hands.** How well
it reads what people draw has not been measured.

In the lab you can take the preparation away and see what happens to a small 3 in a corner.

## Shares are not chances

A share of 99% doesn't mean that the network is right 99 times in 100. Of the 1797 test scans, which 13 people wrote whom it had never met, the network was more than 90% sure of 1719 and got 1672 of
those right, which is 97%. Where it was between 70% and 80% sure it got 14 of 22.
The lab says this beside its answer for a network that you haven't changed.

And it has no way to say "that is no digit". It gives a heart to the 7 with more than 99% of the shares.

## How it learns

Under **Learn** a network starts with random weights and practises on real scans. At each step it takes 32 of them, and moves every weight a little against the gradient of the mean loss, $-\ln p$ of the right digit:

```math
w \leftarrow w - \eta \frac{\partial L}{\partial w}, \qquad \frac{\partial L}{\partial s_i} = p_i - [i \text{ is the right digit}]
```

- **What it practises on:** the first 50, 200 or 1000 of the 1797 test scans. It is tested on the last 797, which it never practises on. The set's own
  training half is not in this repository.
- **Who wrote them:** the list of scans doesn't say, so the same hand may be on both sides of that line.
- **How it differs from the trained networks:** those practised on the 3823 scans of the training half, with Adam. This one takes plain steps of one length $\eta$.
- **What to look for:** with 50 scans it soon gets all of those right and still misreads about one in five of the others. With 1000 it gets about 93% of the others.

The numbers depend on the random start. The same start always gives the same run.

## The tutorial

Under **Tutorial** the lab explains itself in four chapters of short parts, each with something to press or to pull.

### The training set

1. **Examples with answers.** A training set is 1000 pictures, each with the digit that its writer meant.
2. **What the network gets.** 64 numbers from 0 to 16. Try to read them yourself.
3. **A fair mix.** Sorted, each digit has between 98 and 104 examples. All scans of a digit can be laid over each other.
4. **Practice.** A network goes through the set about 16 times, in 500 steps, and the scans that it misreads are marked all the while.
5. **Scans kept back.** The same network takes the test on the other 797 scans.
6. **How many examples?** New networks practise on 10, 50, 200 or 1000 scans, with 1000 steps each.
7. **What it was never shown.** One digit is taken out of practice, and the test shows what the network makes of it.

Nothing there is a recording. Each network is trained in the page as you press, always from the start number 1 with $\eta = 0.3$, so everybody sees the same
numbers: 992 of 1000 and 735 of 797 in parts 4 and 5, and 61%, 79%, 86% and 94% of the test in part 6. Another start gives somewhat different ones.
In part 7 none of the ten networks ever says the digit that it wasn't shown, and each still reads more than 90% of the others.

### Inside one neuron

A neuron gives each of its inputs $x_k$ a weight $w_k$ and adds a bias: $z = b + \sum_k w_k x_k$.

1. **One long sum.** The 64 products, and the sum growing cell by cell, for a neuron that looks for a 0.
2. **Weights of your own.** Paint weights of 1 and −1 to tell two digits apart. Each scan shows up by its sum.
3. **Where the sum begins.** The bias of a neuron that looks for an 8. Without one it finds 93 of the 98, and wrongly says yes to 63 others.
4. **Practice finds the weights.** One neuron learns to find a digit, in 300 steps over all 1000 scans. It makes $-\ln$ of the chance
   $1/(1 + e^{-z})$ that it gives the right word small.
5. **Nothing below nought.** A hidden neuron passes on $\max(0, z)$.

### The hidden layer

1. **A puzzle for one neuron.** Say yes when exactly one of two cells is full. The sums $z$ of the four cases have $z_{10} + z_{01} = z_{00} + z_{11}$, so no weights
   can put the first two above nought and keep the other two from it.
2. **Two neurons in between.** With $h_1 = \max(0, x_1 + x_2)$ and $h_2 = \max(0, x_1 + x_2 - 1)$ the sum $h_1 - 2h_2 - \tfrac12$ does it.
3. **Odd or even?** The same with real scans. After 1000 steps one neuron gets 88% of the test alone, and 94% with 20 in between. The one neuron sees all
   1000 scans at each step, and the network 32. For the ten digits themselves a hidden layer helps only a little.
4. **What each one picks up.** What the 20 neurons of the network from the first chapter pass on for each digit, and the scans that they answer to most.
5. **The answers add up votes.** The parts of an answer's sum, neuron by neuron.
6. **Switch some off.** The network takes the test again. Without neuron 9 it reads 607 of them instead of 735, and without neuron 11 as many as before.

### How one step works

These begin from the same network after only 30 steps.

1. **How wrong is it?** The loss, $-\ln$ of the share that the right answer gets.
2. **One weight, up or down?** The loss over 32 scans against one weight, and its slope. Steps here are five times the slope, so that they can be seen.
3. **All 1,510 at once.** The step for a single scan, from the answers back to the cells. One such step takes a 5 from 9% of the shares to more than 99%, and the
   network from 832 of 1000 to 140.
4. **Thirty-two at a time.** Two new networks learn with $\eta = 0.3$, one from a single scan at each step and one from 32.
5. **How long a step?** The loss against the length of a step along all 1510 slopes, for the same 32 scans.

## What was checked

| What | Against | How close |
| --- | --- | --- |
| The scans in `data/digits/scans.txt` | The checksum of the archive's own file of the test half | The same |
| Scans read right: 1717 with a hidden layer, 1707 without | The record of the training | The same |
| A drawing's 64 numbers, for 27 drawings | [A second version in Python](../python/digit_ink.py), in exact fractions | The same |
| A step of learning | The reference gradient, `digitGradientStep` | $10^{-13}$ |
| The sums on the way, and the end of it | Plain sums, and `digitForward` | $10^{-12}$, and the same |
| Several neurons switched off | The network with their outgoing weights at 0 | The same |
| What the lab says of each of its examples | The network | The same |
| The slopes of one neuron, and of one weight of the network | Differences of the loss | $10^{-6}$ |
| What the page does after a press, also in odd orders | [A stand-in for a browser](../tests/labs/page.mjs), which has no layout | As it should |
| What the tutorial says of its networks | The same networks, trained in the tests | The bounds that its words need |

**Not done:** the preparation of a drawing and the fast learner are in JavaScript, and the first in Python too. They have no version in Rust, Julia or the Wolfram Language, and no
proof in Lean. There is no graphics card version: one pass is 1480 products, and a step of learning took about 0.2 milliseconds in Node on a cloud computer.

## Credit

Alpaydin, E. and Kaynak, C. (1998). *Optical Recognition of Handwritten Digits* [Dataset]. UCI Machine Learning Repository.
[doi.org/10.24432/C50P49](https://doi.org/10.24432/C50P49), under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The scans here are those of its
test half, with only the way the numbers are written changed. The weights were worked out from its training half.

Garris, M. D., Blue, J. L., Candela, G. T., Dimmick, D. L., Geist, J., Grother, P. J., Janet, S. A. and Wilson, C. L. (1994). *NIST Form-Based Handprint
Recognition System*, NISTIR 5469.
