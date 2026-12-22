# Notes on three OEIS conjectures

[Public research index](https://github.com/laurits-rognerud/math-research-index) · [ζ(4)](https://github.com/laurits-rognerud/oeis-conjecture-notes/blob/main/bala-zeta4/bala_zeta4.pdf) · [Hanna](https://github.com/laurits-rognerud/oeis-conjecture-notes/blob/main/hanna-asymptotic-constants/hanna_constants.pdf) · [Inventory](https://github.com/laurits-rognerud/oeis-conjecture-notes/blob/main/inventory-row-sums/inventory_rows.pdf)

Laurits Rognerud, 29 November 2026. These unrefereed research notes were produced with an OpenAI AI agent. Each folder contains a PDF, its LaTeX source and a Python checker.

## Hanna’s sequences A101785 and A101786

On November 27, 2026, Le Duy Phuc conjectured two formulas for the leading asymptotic constants of sequences introduced by Paul D. Hanna. **For A101785, this note is an independent verification of a reformulation of Václav Kotěšovec’s result.** Kotěšovec recorded a polynomial determining that constant on January 4, 2014. Phuc’s cubic expression in the growth rate follows algebraically from Kotěšovec’s theorem of July 17, 2014. For A101786, Kotěšovec gave the growth rate and a numerical constant on September 17, 2013. The note gives Phuc’s cubic for that sequence and derives both cases from one identity valid for every positive real weight. [Note](hanna-asymptotic-constants/hanna_constants.pdf) · [2014 A101785 revision](https://oeis.org/history/view?seq=A101785&v=25) · [Kotěšovec’s paper](https://oeis.org/A212382/a212382.pdf) · [2013 A101786 revision](https://oeis.org/history/view?seq=A101786&v=5) · [Phuc on A101785](https://oeis.org/history/view?seq=A101785&v=84) and [A101786](https://oeis.org/history/view?seq=A101786&v=17)

## Bala’s rational corrections for ζ(4), A013662

In November 2023 Peter Bala proposed an infinite family of rational corrections related to ζ(4), the sum of the reciprocal fourth powers of the positive integers. He gave the first five fractions. The note proves rationality for every index, gives a finite formula for each fraction, and derives the sign and leading size of the approximation error. [Note](bala-zeta4/bala_zeta4.pdf) · [Bala’s original formula](https://github.com/oeis/oeisdata/blob/main/seq/A013/A013662.seq)

## Zou’s inventory-triangle row sums, A402613

Yifeng Zou studied the row sums of Dmitri Papichev’s inventory triangle. Zou recorded a linear lower bound, a quadratic upper bound and evidence for quadratic growth. Write $S_n$ for the sum of row $n$, with rows numbered from zero. The note proves $S_n \ge n(2n+1)/6$ for every row, establishing quadratic growth. Whether $S_n/n^2$ converges as $n$ increases is open. If it converges, its limit is between one third and one half. [Note](inventory-row-sums/inventory_rows.pdf) · [Zou’s row sums](https://oeis.org/A402613) · [Papichev’s triangle](https://oeis.org/A032531)

## Run the checkers

From the repository root, with Python 3 and assertions enabled, run the following commands. Hanna’s checker uses SymPy and mpmath. Bala’s uses mpmath. The inventory checker uses the Python standard library.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install sympy mpmath
python hanna-asymptotic-constants/check_hanna.py
python bala-zeta4/check_zeta4.py
python inventory-row-sums/check_inventory.py
```

Hanna’s checker verifies the parameterized polynomial identities exactly, compares three ways of computing coefficients through index 90, and evaluates normalized coefficients up to index 10,000. Bala’s checker reproduces the five published fractions exactly and checks the partial fractions, finite-sum shifts and series error bounds for indices 0 through 15.

The inventory checker tests the counting argument through row 100 and the final bounds through row 10,000. To also compare each row sum with Zou’s published table, download the table and pass its path to the checker.

```sh
curl -fsSL https://oeis.org/A402613/b402613.txt -o /tmp/b402613.txt
python inventory-row-sums/check_inventory.py /tmp/b402613.txt
```

Each PDF can be rebuilt by running `pdflatex` twice on the corresponding `.tex` file from its folder.
