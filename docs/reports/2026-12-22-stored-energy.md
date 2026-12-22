# Does stored energy build organisation? The answer under spec v0.6

- **Status:** final, 2026-12-22 (due 2026-12-24 18:00, ADR-0026). Independent review: agree with changes, applied (docs/reviews/2026-12-22-written-answer.md).
- **Evidence:** exp-018, exp-019 and exp-020, with exp-010b to exp-017 behind them. All checks (energy ledger, atom counts, determinism, configuration) pass in every run used here.

## The answer
**No, within limits.** In drawn chemistries under these laws, energy can be captured far from its source and kept, sometimes in large amounts. We found no organisation built from it: stored bonds do not gather, do not form long chains, and do not make larger molecules than chance would.

One lead is open. In one chemistry, molecules are somewhat *smaller* than chance would make them, in all four pairs of runs. It is not shown to be organisation, and it does not point towards larger structures.

This is about the chemistries, sizes and times tested. It is not a claim that the laws can never organise.

## What was asked
ARK has atoms, bonds, heat and light, and nothing biological. The question of ADR-0026: *does stored energy build any organisation?* Organisation means a pattern beyond how many bonds of each type there are. Two explanations were open for its absence so far:
- **A.** the stock of stored energy was too small;
- **B.** nothing ties stored bonds to a place, so more of them just fill bonding slots.

## What was found
| Question | Finding | Source |
|---|---|---|
| Does energy reach the whole world? | Not from hot vents alone: they drive chemistry only to 0.8σ (σ = one atom diameter). With excited atoms it travels about 10σ, and light supplies it everywhere. | exp-010b, 012c, 014 |
| Is it kept? | Yes, in 3 of 6 self-catalysed chemistries, but only 18–56 stored bonds per 10⁴ far atoms. | exp-015, 016 |
| Does crowding raise the stock? | No. Doubling the density changed it by factors of 0.56, 0.77 and 1.18. | exp-018 |
| Do large stocks exist? | **Yes.** Three of six chemistries chosen for many free partners hold a steady stock on two seeds: 1572 and 1566 (chemistry 1115), 1073 and 1079 (1095), 383 and 411 (1103) per 10⁴ far atoms. | exp-019 |
| Does a large stock organise? | **Not by our rule.** | exp-019 |
| Was the world too small? | Four times the atoms in one of the three: same stock (1053, 1033), same outcome by the rule. | exp-020 |

**A is not supported.** Stocks 7 to 90 times larger than those of the self-catalysed storers organised nothing by the rule. **The result is what B predicts**, but B was not tested directly.

## What counted as organisation, and how the rule changed
1. **As preregistered,** a change of at least 2% in bonds per atom, bond energy per atom or molecule size, or stored bonds gathering in patches, repeated on a second seed. **This fired twice:**
   - exp-018: molecules in chemistry 1007 at low density were 12% and 15% smaller.
   - exp-019: bond energy per atom in chemistry 1102 was 6% and 8% higher.
2. **Added on 2026-12-22, after the first seed of both experiments had been read and before the second:** the effect must also be more than a change in bond counts. **This makes a "yes" harder**, and without it the formal answer would have been "yes" on those two effects.
   - Why: a stored bond takes a slot that an ordinary bond would have had. That alone changes the averages.
   - Bonds per atom and bond energy per atom are sums over bond counts, so they can never show arrangement. This rules out the 1102 effect.
   - Molecule size is compared with a **swap null**: snapshots without the lock, given the same number of bonds of each type at random between close atoms. It must differ by at least 2% with |z| ≥ 3.8 on seed 1, and by 2% with the same sign on seed 2, both with and without counting the stored bonds.
   - Random swapping gives 8% and 10% of the 12% and 15% in 1007. The rest, 4% and 5%, is not significant.
3. exp-020 was preregistered with the added rule.

## The open lead: chemistry 1095
Molecule size compared with random placement of the same bonds:

| Pair of runs | Counting stored bonds | Not counting them |
|---|---|---|
| 10⁴ atoms, seed 1 | −6.2% | −1.1% |
| 10⁴ atoms, seed 2 | −7.3% | −3.5% |
| 4 × 10⁴ atoms, seed 1 | −10.9% | −7.0% |
| 4 × 10⁴ atoms, seed 2 | −6.4% | −2.3% |
| Mean ± standard error, from the spread between the four pairs | −7.7% ± 1.1% | −3.5% ± 1.3% |

- **By the rule it does not count.** In the larger world the first column passes on both seeds; the second misses on seed 1 (z −3.2 against 3.8).
- **It is probably real in the first column.** All eight values are negative, and we had predicted they would shrink in the larger world. They did not. About 2–3 points come from a flaw of the null, which overshoots by the same amount per bond where there is no lock.
- **It may still be dull.** The null removes ordinary bonds at random. In the real runs, which atoms lose them is not random. We did not test this.
- **What would settle it:** a null that also keeps the number of bonds per atom, applied to the runs already saved, then a fixed test on new seeds.

## How strong is the "no"?
- **Patches: strong in the three large stocks.** Stored bonds of different molecules are neighbours 0.94–1.07 times as often as at random. The bar was 1.5.
- **Chains: strong.** The largest cluster of stored bonds has 15 bonds, among some 4,400 stored bonds.
- **Molecule size: uneven.** The smallest effect that could have passed |z| ≥ 3.8 on seed 1, against the runs without the lock (not counting stored bonds). It uses the t distribution with the effective number of independent blocks; the "smallest detectable" values in the result files leave that out and are too optimistic:

  | Chemistry | Smallest effect that could pass, seed 1 |
  |---|---|
  | 1103 | 1.5% |
  | 1095 | 8% (10⁴ atoms), 15% (4 × 10⁴ atoms) |
  | 1115 | 12% |

  - Against the swap null in the larger world it was 18% on seed 1 and 2% on seed 2.
  - The reason is slow drift: 15 time blocks carry the information of only 2 to 15 independent ones.
  - Runs also differ from each other by more than their own error bars say.
- **Shape and arrangement we did not measure** could be missed: only these four measures were tested.

## Limits
- **Stock:** up to about 1570 stored bonds per 10⁴ far atoms, 4–15% of what the valences would allow.
- **Size and time:** 10⁴ atoms, and 4 × 10⁴ in one chemistry; 3000 τ. Stocks are steady by then, but molecule size still rises by a few percent. Slower processes are not tested.
- **Place:** only the zone more than 14.3σ from a vent centre.
- **Choice of chemistries:** picked because they could store. This shows what can happen, not how often.
- **No large stock is self-catalysed.** Among the 26 drawn chemistries able to store, none has both many free partners and strong self-catalysis, so feedback at a large stock is untested.
- **The larger world** is four copies of a small one. By mid-run the copies shared 2.5% of their bonds or less.

## What we predicted, and got wrong
- Free partners would explain how the stock changes with density: wrong on all three ratios.
- Free partners would rank the six chemistries by stock: they did not, though the choice did find three large stocks.
- The 1095 lead would fade in a larger world: it did not.

## What was put in by hand
The laws are not the ones the project began with. Versions 0.3 to 0.6 added four pieces of physics, each because energy was not carried or kept without it:
1. excited states (energy carried by atoms);
2. kinetic locks (some bonds are slow to make and break);
3. light (a uniform source of excitation);
4. a cap on how much a crowd of catalysts can do.

None names a biological object or behaviour. But storage itself was made possible by these additions; it did not emerge from the first laws. Since 2026-12-21 the laws are frozen, and no law was added or changed for this answer.

## Where this leaves the project
On the ladder (chemistry → compartments → metabolism → heredity → evolution → multicellularity) ARK has **driven chemistry that stores energy**. It has no lasting compartments, metabolism, heredity or evolution.

For the owner to decide; nothing is started:
1. **Write up the map (recommended).** What fraction of random chemistries reaches each rung under strict energy accounting. A clean negative with its limits belongs in it.
2. **Settle the 1095 lead** from saved runs. Cheap, but it can only show a small effect in molecule size.
3. **Go much larger and longer under the same laws** once the RTX 5070 is available. This tests the remaining limits, and needs its own time limit.

## Cost
About 9.5 GPU hours of the 20 allowed. No further run was made after exp-020.
