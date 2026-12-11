# LP modifications for IPM and PDLP solvers

Given a general LP
$$
\mathrm{min}~ c^Tx\quad\mathrm{subject~to}~ L <= Ax <= U;\quad l <= x <= u
$$

## IPM

HiPO and IPX both modify the LP as follows

 - For all single-sided inequalities $a_i^Tx\le U_i$ an explicit slack is introduced to create an
   equation $a_i^Tx+s = U_i$ with $0\le s$

 - For all single-sided inequalities $L_i\le a_i^Tx$ an explicit slack is introduced to create an
   equation $a_i^Tx+s=L_i$ with $s\le0$

- For all double-sided inequalities $L_i\le a_i^Tx\le U_i$ an explicit
   slack is introduced to create an equation $a_i^Tx-s = 0$ with
   $L_i\le s\le U_i$.


## PDLP

HiPDLP modifies the LP as follows

- All single-sided inequalities $L_i\le a_i^Tx$ are negated to give $-a_i^Tx \le -L_i$

- For all double-sided inequalities $L_i\le a_i^Tx\le U_i$ an explicit
   slack is introduced to create an equation $a_i^Tx-s = 0$ with
   $L_i\le s\le U_i$.

