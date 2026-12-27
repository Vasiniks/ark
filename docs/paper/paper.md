# Captured, carried and stored, but not organised: random chemistries in continuous space with an exact energy ledger

*Draft, 2026-12-27. Not submitted anywhere. Authors and affiliations: to be decided by the project's owner. Every number below is traced to a file of this repository in [claims.md](claims.md).*

## Abstract

Artificial chemistries whose structures grow, copy or divide usually owe part of that to rules written for it, or leave open what the process costs in energy. We ask how far a chemistry gets with neither. Atoms with a few traits move by Brownian motion in a continuous two-dimensional world. Molecules are whatever graphs their bonds form. Every reaction obeys detailed balance with the heat bath it exchanges energy with, and every change of energy is booked. Energy enters only through hot spots and, later in the study, a uniform "light". How the atoms of a chemistry interact is drawn at random, not tuned, and every claim about energy rests on a comparison world that lacks it or lacks the law in question. Under the first laws, energy was turned over in all 120 random chemistries we tried, but it reached less than one atom diameter beyond the hot spots. We then made four additions to the laws, each because an experiment had shown a gap. With them, energy is captured, carried about ten diameters, and stored in bonds of which, in the best chemistries, most are still there a hundred time units later. With the measures we used, we found nothing that this energy organises. It did not make large molecules repeat in any of the 104 chemistries, out of 120, that could be judged, which leaves room for at most about 2.8% that do. In runs eleven times longer than before, molecules kept growing in one chemistry, but just as much without energy. Four worlds of a million atoms showed no pattern and no local copies that their twins without energy lacked, and in the three chemistries where we looked for similar molecules rather than equal ones, energy did not favour them either. Last, we selected chemistries that hold much energy in a bond catalysed by its own atoms, the nearest thing to a feedback loop that the laws allow. The loop filled the store faster, but again we found nothing built, though fewer than half of these chemistries made enough large molecules to look for copies. Cycles of reactions that make no single molecule common would have escaped our measures. We report where this map ends, what each test could have seen, what was put in by hand, and the mistakes in our own plans.

## 1. Introduction

How much of life's organisation follows from physics and chemistry alone, and how much has to be there already? Artificial chemistries are a natural place to ask [1, 2]. They have shown self-copying molecules, dividing cells and evolving populations. When one looks at how, there are usually two gaps. Either the rules contain the behaviour, for example a reaction that copies a strand, or the energy bill is missing: bonds form and break without anyone checking whether a machine that runs for free has slipped in.

This paper closes both gaps at once and reports what is left. The rules of the study were:

1. No cells, membranes, genomes or organisms in the simulation code, and no rule for copying, feeding, moving or growing.
2. Matter is conserved exactly, every reaction obeys detailed balance, and every change of energy is booked.
3. The traits of a chemistry are drawn from a fixed distribution, not tuned. The few constants of the laws themselves were set by us and are the same for all chemistries (Section 3.4). Chemistries designed by hand were used only to show that something is possible at all, and are labelled as such.
4. A law may be added only when an experiment has shown that it is needed.

The question is how far up a ladder such a world climbs: chemistry, compartments, metabolism, heredity, evolution. The answer, so far, is that it stops on the first rungs. We think the way it stops is worth reporting. Each step that worked needed its own law. Once energy could be captured, carried and stored, we looked for anything built with it, in more time, in more chemistries, at other densities and in larger worlds, and found nothing.

## 2. Related work

**Systems that grow, copy or divide.** Lattice models showed self-maintaining and self-reproducing cells early on [3, 4]. Hutton's molecules copy themselves, and his cells carry genes, make enzymes and divide, through a set of local reaction rules written for the purpose [5, 6]. In the first of these the copiers appear by themselves from a random soup; the rules that make copying possible are given. Fellermann and others simulated the full life cycle of a designed protocell [7]. In Cabaret's particle system, vesicles made from four kinds of particles grow, repair themselves and reproduce in two dimensions [8]. These works show that such behaviour can be had. We ask what appears when nobody has arranged for it.

**Emergence without a rule for it.** Self-reproducing structures appear in a chemistry of logical expressions with conserved matter [10] and in soups of interacting programs [11]. Mass-conserving cellular automata support localised patterns with rules of their own [12]. These systems have no notion of what a reaction costs in energy.

**Chemistry as graphs.** Molecules as labelled graphs and reactions as graph rewriting go back to Benkö and others [13], and general tools exist [14]. Müller and others worked out when an abstract network can stand for a real chemistry at all, with matter conserved and no machine that yields energy from nothing [15]. These models have no space.

**Energy and thermodynamics.** Closest to our world in its physics is DigiHive: particles that bond and collide in a continuous two-dimensional space, with conserved mass and energy, bond and activation energies, and photons that carry energy away [9, 28]. Its aim is different. Its structures carry functions written in a programming language, and the studies build the parts of a self-replicating system from them. We found no condition of detailed balance in its longest description, a thesis [28]; the later article [9] we know only in part. Ducharme and others also built a simulator around bond and internal energy, with controlled supply and removal of energy [17]. Closest in its question is the work of Virgo and others, who showed that simple chemistries which respect reversibility can organise into complex autocatalytic cycles. Their model describes no space, and the direct reactions had to be suppressed for the cycles to appear [16]. Driven random reaction networks can drift towards states finely tuned to their energy source [18], and driven particles exploring a toy chemical space can settle into structures that resonate with the drive [19], in line with the idea of dissipative adaptation [20]. In those studies the drive suits some states better than others by design. Ours is plain heat and light.

We found no earlier work that combines molecules as graphs, continuous space, detailed balance with a closed energy ledger, chemistries drawn rather than chosen, and a comparison world without energy. What is new is the combination, and the survey that it allows; each part exists on its own. We may have missed some work.

## 3. The world

### 3.1 Atoms, molecules, chemistries

Atoms are discs in a periodic square. The unit of length is the atom's diameter σ, the unit of energy is k_BT₀, with T₀ the temperature of the background, and the unit of time is τ = σ²/(μk_BT₀), about the time an atom needs to diffuse its own size. An atom has a type and may hold as many bonds as its type's valence, from 1 to 4. A molecule is a connected set of bonded atoms. The program has no list of molecules; they are found afterwards, for measurement only.

A chemistry has 3 to 8 types. Each type has a handful of random angles, and all interactions follow from sums of angles: how strongly two types attract, how much energy their bond holds (from −4 to +4 k_BT₀, so some bonds are downhill and some uphill), and which reactions the type catalyses. Because the form is a cosine of a sum, like does not attract like by default, and nothing in it favours copying. Valences, angles and the shares of the types are all drawn from a seed. Chemistries are named by their seeds, 1001 to 1120 for the main set.

### 3.2 Motion and reactions

Atoms follow overdamped Langevin dynamics, integrated with the scheme of Leimkuhler and Matthews [21]. Three reactions change bonds: two atoms form a bond, a bond breaks, or an atom swaps one partner for another. A reaction is proposed with equal probability in both directions and accepted with probability

P = exp(−[max(E_i, E_f) + G − E_i] / k_BT),

where E_i and E_f are the energies before and after and G is a barrier shared by both directions. At uniform temperature this gives detailed balance exactly. An atom near a reaction may lower its barrier if its catalytic angle fits, so catalysts change speeds, never equilibria.

### 3.3 Energy in, and where it goes

Hot spots, or vents, have three times the background temperature. A vent's heat shakes atoms and speeds up reactions inside it, and what is made there drifts out into the cold. In the final laws there is a second source, a uniform light: a bath at the same three-fold temperature that acts only on an atom's excited state (Section 3.4).

Heat is booked for every step of every atom, following Sekimoto [22], and for every reaction, at the temperature where it happens. The sum must equal the change of the total energy, and it is checked throughout. The integrator's own error has a separate line, so that it cannot hide.

### 3.4 What was added by hand

The first laws had only heat. Four additions followed, each after an experiment had shown the need (Table 1). They are general laws with drawn parameters, but we wrote them because we wanted energy to be carried and kept. They are the largest human contribution to the result and should be read that way. Their constants, such as the height of the lock or the temperature of the light, are ours too. They were set by estimates or by matching constants already there. One of them matters most for what follows: the barrier that protects an excited atom was raised, after an estimate and before any run with vents under that law, so that the energy would travel far enough.

**Table 1.** The additions to the laws.

| Version | Addition | The gap that it answers |
|---|---|---|
| v0.3 | **Excited state.** An atom can hold 3 to 7 k_BT₀, by type, and can spend it on making a bond. | Energy did not leave the vents (Section 5.2). |
| v0.4 | **Kinetic lock.** About 10% of the pairs of types get a much higher barrier, so their bonds form and break slowly unless an excited atom helps. | Energy was used far away but not kept (Section 5.3). |
| v0.6 | **Cap on catalysis.** A crowd of catalysts lowers a barrier by no more than one perfect catalyst. | In crowds, locked bonds were lost at once (Section 5.4). |
| v0.6 | **Light.** Atoms anywhere can be excited, not only in vents. | Too few excited atoms far from the vents (Section 5.4). |

The last two were adopted together, because neither was enough alone. Light had failed the test that we had set for it by itself (3 of 6 chemistries that store; it was 1). Other ideas were tested and rejected: stiff bond angles with bonds that cannot cross, a uniform increase of all bond energies and barriers, and carrying energy through slow bonds alone. On 2026-12-21 the laws were frozen, and nothing has been added since.

### 3.5 What is measured

We use four kinds of measure. *Far* from the vents means at least 4.7 σ from a vent's edge, about 90% of the area.

- **Stored bonds:** bonds between types whose pair is locked and uphill in energy. The *stock* is the number of far stored bonds per 10⁴ far atoms, with the lock on, minus the same with the lock off.
- **Size:** the number of atoms in a molecule, averaged over all far bonds, so that a molecule counts by its bonds. Large molecules dominate it.
- **Repeats:** the chance that two molecules of at least 8 atoms are the same kind. Kinds are told apart by a graph hash of the Weisfeiler–Lehman type [23]. A molecule that is copied, or that wins a competition, raises this number.
- **Space:** whether stored bonds or equal molecules lie closer together than chance, and whether the density of molecules is uneven over long distances.

In the experiments on storage, a chemistry counted as *organised* if the lock changed one of three quantities by at least 2% with z ≥ 3.8 (z is a difference divided by its standard error), and again in the same direction with a second seed: bonds per atom, bond energy per atom, or size. A fourth way was that stored bonds lie together at least 1.5 times as often as chance.

### 3.6 Two programs

The laws exist twice: as a slow, exact reference program for the processor and as a fast one for graphics cards. Random numbers come from a counter-based generator [24], so a run can be repeated bit for bit on the same machine and build. The study began on a laptop (Apple M2 Pro) and moved to a desktop computer (Nvidia RTX 5070) for its last four experiments. Before that move counted, the fast program on the new machine was compared with the reference in one chemistry, over 16 worlds on each side. Eight of nine quantities agreed within limits set in advance. The ninth, entropy production, stayed unclear, so no result from that machine rests on it. Worlds are never compared across machines.

![A piece of two worlds of chemistry 1007, with energy and without.](fig1-world.png)

**Figure 1.** The same chemistry (1007) after 33,000 τ with energy (left) and in its twin without (right): the middle of each world, 44 σ wide, from worlds of 90,000 atoms. Large molecules form dense clumps in both. Stored bonds are the bonds of locked pairs.

## 4. How the study was run

**Plans first.** Each of the 35 experiments has a file with the question, the measures, the pass marks and a table that assigns an action to every possible outcome. In all 35 the plan was committed to the repository before the result. Later changes are marked as such, and failed predictions are kept.

**A world to compare with.** A driven world is judged against one that differs in a single thing. To test the effect of energy, that is a *twin*: the same atoms and laws, with vents and light at background temperature. In the experiments from the longer runs on (Sections 5.7 to 5.11), a world and its twin start from the same state, one that hot vents have already worked on, for 700 τ under the first laws or, in the first test of longer times, for 3000 τ in a lit world. So the twin is a world that runs down, not one at rest. To test a law, it is the same driven world without that law. The twin matters more than any other choice we made. Driven worlds do many interesting things, and most of them happen in the twin too.

**Reviews.** From the second day on, plans, results and the adoption of laws were reviewed by a second language model that was given the files and not our conclusion. The reviews are in the repository, including those that found us wrong and those in which the reviewer was wrong.

**Who did the work.** The simulations, the analysis and this text were made by an AI agent (Claude, by Anthropic) under a plan approved by the project's human owner, who also decided to freeze the laws, to try longer runs and larger worlds, and to add the last session of computing (Section 5.11). No person has yet checked every step. The repository contains the full log.

## 5. Results

### 5.1 The books balance

Without an energy source the world must come to rest at the right equilibrium. Six of seven checks of this passed, among them conservation, the ledger, and the bonded share of atoms against the Boltzmann distribution. The seventh, that no kind of bond drifts, failed in 1 of 153 tests, in a chemistry that was still settling. We let it stand as a failure. Its lesson was that such worlds settle slowly, and that a driven world has to be compared with a twin and not with an assumed state of rest.

In the first survey of 120 random chemistries, 168,240 checks of atoms, bonds and energy found no violation.

### 5.2 Energy is turned over everywhere, and stays where it enters

In that survey every chemistry had a world with four vents and a twin without. The vents raised the production of entropy in 120 of 120 chemistries, by 45 to 453 k_B per τ. They changed little else. Twelve chemistries stayed a gas and 108 formed clusters, with vents and without, and not one changed its class. In about half the chemistries at least one measure of organisation shifted, and where molecule size changed, the molecules were mostly smaller.

The reason became clear when we followed the energy itself (Figure 2). The energy taken up in a vent is given back close to its edge, and what is left falls off with distance over a length that we call the reach. It is the length √(Dt) of carriers that diffuse with coefficient D and lose their energy after a time t, fitted to the energy released around the vents. In 12 chemistries the median reach was 0.81 σ (95% interval 0.72 to 0.95). A bond made in the heat is worth nothing a step later, because the same catalysts and barriers that made it quickly also unmake it quickly.

![How far the energy reaches beyond a hot spot, before and after the excited state was added.](fig2-reach.png)

**Figure 2.** The reach: the length over which the release of vent energy falls off with distance from the vent. Each dot is one chemistry; diamonds and bars are medians with 95% intervals. Before: total energy. After: the part carried by excited atoms.

### 5.3 It can be carried

With the excited state, atoms charged in a vent keep their energy long enough to diffuse away. We first tried a chemistry designed for the test. Our planned measure, the reach of all energy together, stayed at 0.65 σ, because most of the energy still travels in bonds and is given back at the rim. We then separated the part carried by excited atoms, in an analysis defined after seeing that result but before computing it. This part reached 7.1 σ (6.4 to 7.8), and it paid for uphill bonds far from the vent.

In eight random chemistries the reach was 9.8 σ (8.5 to 11.0). None of them was better organised for it, in runs of about 5000 τ. For bonds and bond energy that test was sharp; for molecule size it was not, and in the worst case a change of 13% would have been missed. The energy arrived, was used to make a bond, and was lost when that bond broke.

### 5.4 It can be stored, if two conditions are met

In the designed chemistry, a kinetic lock was enough: 81% of the locked bonds far from the vent were still there 100 τ later, and the stock spread through the world. In random chemistries the same law stored nothing, in 0 of 6. Two things were missing, and we found them one at a time.

*Supply.* Few excited atoms get far from the vents. With light everywhere, 1 of 6 chemistries stored, and two more missed the bar narrowly.

*Protection.* The other three were chemistries in which the atoms of the locked bond also catalyse it. That helps when the bond is made, but in a crowd of such atoms their effects add up and cancel the lock. With catalysis capped, and light on, 3 of 6 chemistries of this kind stored, and all three did so again with a second seed. With the cap but without light, none of these three did.

Figure 3 shows the two conditions acting together. The six chemistries of the last test were not a random sample: they were all that we had in which the locked pair catalyses itself, a property of about 5% of the chemistries drawn.

![Stored bonds under four versions of the laws, in three chemistries.](fig3-storage.png)

**Figure 3.** Stored bonds that the lock adds far from the vents, in worlds of 10⁴ atoms, under four versions of the laws. These are the three chemistries that store with both additions, picked for that reason, so the figure shows what each addition does there, not how common storage is.

### 5.5 We found nothing that a large stock organises

The stocks of these three chemistries were small, 19 to 47 stored bonds per 10⁴ far atoms. Perhaps there was simply too little to build with. Changing the density did not help: at twice the usual density the stock was 0.56, 0.77 and 1.18 times as large, at half of it 1.14, 0.83 and 0.80 times.

We then picked, from the random set, the six chemistries whose storing atoms had the most free partners: atoms of the right type with a free place, estimated from the start state. Three of them held several hundred to more than a thousand stored bonds per 10⁴ far atoms, and did so again with a second seed (Table 2). In a world four times as large, chemistry 1095 held nearly the same stock per atom, 1053 and 1033 on two seeds.

**Table 2.** The three chemistries with a large stock, out of six picked for their free partners.

| Chemistry | Stock per 10⁴ far atoms, first seed | Second seed | Still there after 100 τ |
|---|---|---|---|
| 1115 | 1572 | 1566 | 87% |
| 1095 | 1073 | 1079 | 86% |
| 1103 | 383 | 411 | 75% |

None of these three was organised by its stock. Stored bonds did not gather in patches, and molecules did not become larger than the added bonds would make them by chance.

Elsewhere in this series, however, our rule for "organised" was met twice. By the rule as we had written it, the answer would have been yes, and it is a no only by a comparison that we added later. In chemistry 1007 at half the usual density, molecules were 12% and 15% *smaller* with the lock. In chemistry 1102, bonds held 6.4% and 7.8% more energy per atom. In both, stored bonds had taken the places of ordinary bonds. That changes the number of bonds of each type. Random placement of the same bonds gives most of the first effect, and what is left of it does not pass our bar; the second is itself a count of bonds. We therefore asked for an effect beyond random placement. This was added after seeing the first seed and before reading the second, and by it neither case counts as organisation. We think that this reading is right, but a reader should know that it came late.

One lead stayed open. In chemistry 1095, molecules are somewhat smaller than the same bonds placed at random would make them, by 3.5% ± 1.3% over four pairs of worlds (7.7% ± 1.1% with the stored bonds counted in, of which 2 to 3 points come from a flaw in the comparison). We did not follow it, since it points to less building, not more.

### 5.6 No containers

Compartments were studied before the four additions, and not again after them. Dense clumps enclose small pockets all the time, but the median pocket lasted 5 τ, the time between two pictures, and there were as many without energy. We then tried to make lasting ones on purpose.

- **Rings of bonds.** The life of an isolated ring grows exponentially with the barrier, as theory says. But when we raised bond energies and barriers in 48 random chemistries, at most 3 had a ring that lasted 100 τ, against the 20% that we had asked for. What keeps a ring closed also freezes everything around it.
- **Vesicles.** We placed a finished vesicle of designed two-sided molecules in the world, a double layer closed into a ring. Even with the attraction between atoms doubled, it opened within 15 τ and later fell apart into small droplets, probably because in two dimensions a droplet is the better shape for such molecules. In no run did one form by itself.

### 5.7 More time

Four worlds, two each of chemistries 1007 and 1095, were continued to 33,000 τ, eleven times their former length, each with a twin whose energy was switched off. No measure passed our rule for growth. One came close. In chemistry 1007 the molecules of both lit worlds had grown over the last third, by 29.5% and 8.2%, and those of the twins had not. Only the second value was too uncertain to pass.

So we repeated this chemistry alone, with new seeds and in worlds nine times larger (Figure 5). Now both lit worlds passed the rule for growth, by 14.1% and 23.2%. But the twins grew as well, by 18.1% and 23.2%. Molecules in this chemistry do keep growing for as long as we have watched. They need no energy for it. It is slow settling.

### 5.8 More chemistries

Perhaps organisation is rare and we had looked in the wrong chemistries. We ran all 120 random chemistries under the final laws and asked in which of them energy makes large molecules repeat. The pass mark was twice the repeats of the twin, beyond doubt (z ≥ 5).

Only chemistries whose lit world repeated enough were given a twin, since the others could not pass. That leans the comparison, if at all, towards energy. In 28 chemistries molecules repeated enough to need a twin. None passed (Figure 4). The median ratio of lit to dark was 0.97 and the highest 1.14. Where molecules repeat, they do so because of their bond energies, with or without a source. In four chemistries energy lowered the repeats by a fifth or more; in none did it raise them that much.

Of the 120, 16 made too few large molecules to judge. For the other 104, finding none means that up to about 2.8% of such chemistries could still do it (one-sided 95% limit), for this start, this size and runs of 1500 τ. And it holds for exact copies only (Section 6).

![Repeats of large molecules with energy and without, in 28 chemistries.](fig4-breadth.png)

**Figure 4.** Repeats with energy against repeats without, for the 28 chemistries in which they are common enough to compare. On the line, energy makes no difference.

![Growth of molecules over time in chemistry 1007.](fig5-time.png)

**Figure 5.** Molecule size in chemistry 1007, in worlds of 90,000 atoms, averaged over four spans of time. Two worlds with energy and their two twins without.

### 5.9 More space

A structure may need room. We ran four chemistries, all picked for what small worlds had shown, in worlds of a million atoms, 1581 σ wide, for 3000 τ, each with a twin. We looked for two things (Table 3): large molecules or stored bonds spread unevenly over distances of 40 σ and more, and equal molecules lying near each other, as they would if something were being copied on the spot.

**Table 3.** Worlds of a million atoms. *Unevenness* is the largest ratio of lit to dark over all distances and both measures (for 1115 stored bonds only, as it makes almost no large molecules); the pass mark was 1.5. *Copies nearby* is the number of equal neighbours over the number expected by chance; the pass mark was 2, and twice the value of the twin.

| Chemistry | Unevenness, lit over dark | Copies nearby, lit | Copies nearby, dark |
|---|---|---|---|
| 1095 | 0.99 | 0.96 | 0.98 |
| 1007 | 1.08 | 1.23 | 1.22 |
| 1016 | 1.01 | 1.09 | 1.10 |
| 1115 | 0.75 | too few large molecules | too few large molecules |

Nothing passed. In the two chemistries where we can compare, molecule size and the numbers of bonds and stored bonds per atom matched those of the small worlds within 2%. What did happen, happened in lit and dark worlds alike: in three of the four, the atoms slowly gathered into denser clumps, as a cooling vapour does, and had not finished at the end. We looked at this only afterwards. In 1095 the clumping of the atoms was about a third stronger with energy. That is below the pass mark of one half, and it rests on one pair of worlds, so we count it neither as a pattern nor as proof that there is none.

The planned test for copies had a hole. To guard against flukes it leaves out one region of the world at a time, and so it can never accept copies that all lie in a single region, which is exactly how a first copier would begin. We found this after the result and added a direct search for the most crowded kind of molecule at five moments of each world. In 1095 and 1007 it found nothing beyond chance. In 1016 some common molecules lie slightly closer together than chance, with energy and without. We tried the search on worlds with planted copies: three equal neighbours of a rare kind are found at least 19 times in 20.

### 5.10 Similar molecules

Everything so far counts exact copies. We went back to the saved worlds of chemistries 1095, 1007 and 1016 (Sections 5.7 and 5.9), five pairs in all, and looked for molecules that are alike. A molecule is described by its pieces: each atom with the types of the atoms bonded to it. Two molecules are *relatives* if the pieces they share are at least 60% of all the pieces of both, a shared one counted once. We asked whether large molecules are relatives more often with energy, whether relatives lie near each other, and whether any place is crowded with them. A chemistry with few types makes similar molecules by counting alone. So there was a second comparison besides the twin: the twin given the lit world's number of bonds of every type, placed at random.

Nothing passed. Relatives were rarer with energy, 0.31 to 0.94 times as common as in the twin, and near each other about as often as chance has it, 0.94 to 1.17 times. Energy adds bonds and moves them, which mixes the molecules up, and random placement does most of the same. One small difference is left. In 1095, relatives are 1.21 times as common as random placement makes them, where we had asked for 1.5. We do not know why. Our one idea, that stored bonds close rings more often than chance, was wrong.

### 5.11 A store that helps to fill itself

One case was still missing. In the three with large stocks, the atoms of the locked bond do not catalyse it strongly, and among the 26 of our random chemistries that have a pair able to store, none combines many free partners with strong self-catalysis. Yet a stored bond that is catalysed by other atoms of its own two types is the nearest thing to a feedback loop that these laws allow. We therefore drew 10,000 new chemistries from the same distribution and selected the 34 that have both, about 1 in 300: self-catalysis of at least half the greatest possible strength, and an estimate of free partners of at least 300, where the three chemistries of Table 2 have 206 to 1583. We ran 30 of them; the time set for computing ended before the other four, and before a planned repeat with a new seed in larger worlds (Section 7). Each was run in worlds of 10⁴ atoms for 2000 τ, in three versions: with energy, without, and with energy but without self-catalysis of the stored bond. For the third we set the entries of the catalysis table that cause it to zero by hand. It is a control and nothing else. The stock is here the number of far stored bonds with energy minus that without.

*Nothing was built that we could see.* A pass would have counted as a finding only if the repeat had confirmed it, but there was none to confirm. In 21 of the 30 the stock was 300 or more per 10⁴ far atoms. None passed a mark for the size of molecules, for copies, for relatives or for patches of stored bonds, judged against the twin and against the same bonds placed at random. Copies and relatives could be judged in 12 of the 30 only; the others made too few large molecules. The closest was a chemistry whose stored bonds lay together 1.31 times as often as under random placement, where 1.5 was needed.

*The store fills faster.* With self-catalysis, half of the final stock was there after 75 τ instead of 300 τ (medians). Is the stock also larger? We had predicted that it is not, because one catalyst speeds up the making and the loss of a bond alike, and a crowd of them the loss even more. Over the second half of the runs it was larger, by a factor of 1.21 (95% interval 1.04 to 1.23, 27 chemistries). This is the median over the chemistries with a stock of at least 100 in one of the two versions. By our rule this is unclear: neither a gain nor the absence of one. When we looked at the course of it afterwards, the factor had shrunk all along, from 2.39 in the first 500 τ to 1.14 in the last 500 τ, while the worlds without self-catalysis were still filling. We cannot say whether it would vanish. The laws leave room for a small lasting gain, which our prediction had overlooked: a stored bond is also lost when an atom swaps partners, and self-catalysis speeds that up less. Swaps were about 10% of the losses, counted over whole worlds. If self-catalysis speeds up all other steps by one common factor, and if that share also holds far from the vents, the gain by this route cannot be much larger than 10%.

## 6. What the tests could have seen

A negative result is worth as much as the test's power to say otherwise.

- **Organisation with a small stock** (Section 5.5, the three self-catalysed chemistries): a change of about 1% in bonds or bond energy per atom would have been seen. Molecule size was measured less well; changes below 14% could have been missed in one of the three.
- **Breadth:** with the errors of these runs, a doubling of the repeats would have stood out clearly (z ≥ 6) in every pair.
- **Copies in the large worlds:** if spread over the whole world, from a little over 2 to 4 times chance, depending on the chemistry. In a single spot, three neighbours of a rare kind. A few extra copies of a molecule that is already common would be missed.
- **Patterns in the large worlds:** above 160 σ, waves stronger than 7% to 32%, depending on the chemistry and the measure. At 40 to 80 σ only strong ones, of 23% or more.
- **Similar molecules in the large worlds,** tried with families planted in the start states: relatives gathered in patches, if they were 2% of the large molecules in 1095, 10% to 15% in 1007 and 30% in 1016. A single crowd, from about 6 to 12 relatives in one place. A family spread over the whole world only if it was 15% to 40% of the large molecules, and in 1016 not at all.

In most chemistries we looked only for *exact* copies of molecules of at least 8 atoms. Similar ones were sought in the three chemistries of Section 5.10 and in the 12 of Section 5.11 that could be judged. A cycle of reactions that sustains itself without any one molecule becoming common [25, 26], or a composition that is inherited without a sequence [27], would not be seen by any of our measures. We consider this the most important blind spot of the study.

## 7. Limits, and mistakes in our plans

**Limits.** The world is flat, which probably makes containers harder, and containers were not tried again once energy could be stored. Most of our random chemistries form clumps, so the map says little about others. The time step leaves a mark: halving it shifted the extra production of entropy in driven worlds by 4.3% in one test chemistry and 17.0% in another, so rates in chemistries that form networks may depend on the time step by up to 20%. The chemistries in Sections 5.5, 5.7 and 5.9 were picked for what they had shown before. The large worlds had one seed per chemistry and were not at rest when we stopped. Each chemistry of the survey had a single starting state. The chemistries of Section 5.11 were selected for two traits, so they say nothing about random chemistry in general. They had one seed each. Four of the 34 and a planned repeat in larger worlds were not run, because the ten hours of computing that we had set were over. By mistake they had even been exceeded, by 1.7 hours, in which the last 6 of the 30 were finished. The 24 finished in time give the same picture (a stock 1.23 times as large, 1.06 to 1.23).

**Mistakes.** We list those that could have changed a conclusion.

1. The first integrator was too inaccurate for our own equilibrium checks and was replaced. In the first driven worlds, the speed of reactions depended on the time step. Both were found by planned checks and corrected before the survey.
2. The measure of reach planned for the excited state added up two channels and hid the one that mattered (Section 5.3).
3. The first rule for organisation could be satisfied by a mere change in the number of bonds (Section 5.5).
4. The rule for growth took a steady rise for noise, which made it stricter than intended. That is one reason why the case of chemistry 1007 stayed open until it was repeated.
5. The planned test for copies was blind to the case it was meant for (Section 5.9).
6. When we moved to the new machine, we assumed that all chemistries vary equally from run to run. One does not, and it raised a false alarm that took a second experiment to clear.
7. In Section 5.11, our check for stocks that are still rising was too coarse, so worlds that were still filling passed as finished. And the reasoning behind our prediction had left out swaps.

Several predictions failed too. The best known to us: free partners were expected to rank the chemistries by their stock, and did not.

## 8. Discussion

Three steps worked, and each needed a law of its own. Energy is *captured* in every chemistry as soon as there is a hot spot. To be *carried*, it needs a form that catalysts cannot spend at once. To be *stored*, it needs a slow bond, a way around the slowness that only energy can use, and protection from crowds. None of this came from random drawing alone, but once the laws allowed it, random chemistries did it without further help. We take the four additions as a list of what the first laws lacked for this, not as proof that no other list would do.

The next step did not follow, as far as our measures can see. Why not? We have an interpretation, not a result. A stored bond is a bond like any other: it takes up a place, joins two atoms and waits. Nothing in the laws lets a stored bond decide what is made next. In a cell, stored energy is spent by machinery that is itself made with that energy. The nearest thing to such a loop here is a locked bond that is catalysed by its own atoms. Where such a bond also had many free partners to work with, it filled its store faster and built nothing that we could see (Section 5.11). The laws suggest a reason. An atom catalyses its neighbours' reactions whether it is bonded or not, so a stored bond brings no new catalyst into the world. It only holds two of them in one place, and having more such bonds adds little to the power to make more. If that is right, a loop would have to run through several reactions, each making what the next one needs. We have not looked for such cycles, and that is where we would look next.

The twins changed our reading again and again. Growing molecules, dense clumps, repeating molecules, closed pockets: all of these are in the driven worlds and could be shown in a striking film, and all are in the twins as well. In a system whose energy source can be switched off, such a twin costs one more run. We suggest it wherever the claim is that a driven system organises itself.

None of this shows that such laws can never lead further. We have looked at 120 chemistries in one distribution and at 30 selected from it, at worlds of up to a million atoms, for up to 33,000 τ, with measures that see copies, sizes and patterns and little else. Within those bounds, energy that could be captured, carried and stored did not build anything that we could tell from its twin.

## 9. Data, code and reproducibility

Laws, programs, plans, results, reviews and the log are in the project's repository under the Apache 2.0 license. The laws are in `docs/spec/spec-v0.6.md`, each experiment in `lab/experiments/`, the decisions in `docs/adr/`. A run is identified by the version of the laws, the seed of the chemistry, the seed of the run and the commit. Raw runs are too large for the repository; those made on the desktop computer are kept there, the earlier ones on the laptop. Figures 2 to 5 are drawn from result files in the repository by `docs/paper/figures.py`, Figure 1 from a small extract. `docs/paper/claims.py` recomputes the numbers in this text from their sources and fails if one does not match.

## References

1. P. Dittrich, J. Ziegler, W. Banzhaf. Artificial chemistries: a review. *Artificial Life* 7(3):225–275, 2001. doi:10.1162/106454601753238636
2. M. A. Bedau, J. S. McCaskill, N. H. Packard, S. Rasmussen, C. Adami, D. G. Green, T. Ikegami, K. Kaneko, T. S. Ray. Open problems in artificial life. *Artificial Life* 6(4):363–376, 2000. doi:10.1162/106454600300103683
3. N. Ono, T. Ikegami. Self-maintenance and self-reproduction in an abstract cell model. *Journal of Theoretical Biology* 206(2):243–253, 2000. doi:10.1006/jtbi.2000.2121
4. D. Madina, N. Ono, T. Ikegami. Cellular evolution in a 3D lattice artificial chemistry. In *Lecture Notes in Computer Science*, pp. 59–68, 2003. doi:10.1007/978-3-540-39432-7_7
5. T. J. Hutton. Evolvable self-replicating molecules in an artificial chemistry. *Artificial Life* 8(4):341–356, 2002. doi:10.1162/106454602321202417
6. T. J. Hutton. Evolvable self-reproducing cells in a two-dimensional artificial chemistry. *Artificial Life* 13(1):11–30, 2007. doi:10.1162/artl.2007.13.1.11
7. H. Fellermann, S. Rasmussen, H.-J. Ziock, R. V. Solé. Life cycle of a minimal protocell: a dissipative particle dynamics study. *Artificial Life* 13(4):319–345, 2007. doi:10.1162/artl.2007.13.4.319
8. T. Cabaret. Emergence of autopoietic vesicles able to grow, repair and reproduce in a minimalist particle system. arXiv:2311.10761, 2023.
9. R. Sienkiewicz, W. Jędruch. DigiHive: artificial chemistry environment for modeling of self-organization phenomena. *Artificial Life* 29(2):235–260, 2023. doi:10.1162/artl_a_00398
10. G. Kruszewski, T. Mikolov. Emergence of self-reproducing metabolisms as recursive algorithms in an artificial chemistry. arXiv:2103.08245, 2021.
11. B. Agüera y Arcas, J. Alakuijala, J. Evans, B. Laurie, A. Mordvintsev, E. Niklasson, E. Randazzo, L. Versari. Computational life: how well-formed, self-replicating programs emerge from simple interaction. arXiv:2406.19108, 2024.
12. E. Plantec, G. Hamon, M. Etcheverry, P.-Y. Oudeyer, C. Moulin-Frier, B. W.-C. Chan. Flow-Lenia: towards open-ended evolution in cellular automata through mass conservation and parameter localization. arXiv:2212.07906, 2022.
13. G. Benkö, C. Flamm, P. F. Stadler. A graph-based toy model of chemistry. *Journal of Chemical Information and Computer Sciences* 43(4):1085–1093, 2003. doi:10.1021/ci0200570
14. J. L. Andersen, C. Flamm, D. Merkle, P. F. Stadler. A software package for chemically inspired graph transformation. In *Lecture Notes in Computer Science*, pp. 73–88, 2016. doi:10.1007/978-3-319-40530-8_5
15. S. Müller, C. Flamm, P. F. Stadler. What makes a reaction network "chemical"? *Journal of Cheminformatics* 14(1), 2022. doi:10.1186/s13321-022-00621-8
16. N. Virgo, T. Ikegami, S. McGregor. Complex autocatalysis in simple chemistries. *Artificial Life* 22(2):138–152, 2016. doi:10.1162/artl_a_00195
17. V. Ducharme, R. Egli, C. Y. Legault. Energy-based artificial chemistry simulator. In *Artificial Life 13*, pp. 449–456, 2012. doi:10.1162/978-0-262-31050-5-ch059
18. J. M. Horowitz, J. L. England. Spontaneous fine-tuning to environment in many-species chemical reaction networks. *PNAS* 114(29):7565–7570, 2017. doi:10.1073/pnas.1700617114
19. T. Kachman, J. A. Owen, J. L. England. Self-organized resonance during search of a diverse chemical space. *Physical Review Letters* 119(3):038001, 2017. doi:10.1103/PhysRevLett.119.038001
20. J. L. England. Dissipative adaptation in driven self-assembly. *Nature Nanotechnology* 10(11):919–923, 2015. doi:10.1038/nnano.2015.250
21. B. Leimkuhler, C. Matthews. Rational construction of stochastic numerical methods for molecular sampling. *Applied Mathematics Research eXpress*, pp. 34–56, 2012. doi:10.1093/amrx/abs010
22. K. Sekimoto. Langevin equation and thermodynamics. *Progress of Theoretical Physics Supplement* 130:17–27, 1998. doi:10.1143/PTPS.130.17
23. N. Shervashidze, P. Schweitzer, E. J. van Leeuwen, K. Mehlhorn, K. M. Borgwardt. Weisfeiler-Lehman graph kernels. *Journal of Machine Learning Research* 12(77):2539–2561, 2011.
24. J. K. Salmon, M. A. Moraes, R. O. Dror, D. E. Shaw. Parallel random numbers: as easy as 1, 2, 3. In *Proc. 2011 International Conference for High Performance Computing, Networking, Storage and Analysis*, pp. 1–12, 2011. doi:10.1145/2063384.2063405
25. S. A. Kauffman. Autocatalytic sets of proteins. *Journal of Theoretical Biology* 119(1):1–24, 1986. doi:10.1016/S0022-5193(86)80047-9
26. W. Hordijk, M. Steel. Detecting autocatalytic, self-sustaining sets in chemical reaction systems. *Journal of Theoretical Biology* 227(4):451–461, 2004. doi:10.1016/j.jtbi.2003.11.020
27. D. Segré, D. Ben-Eli, D. Lancet. Compositional genomes: prebiotic information transfer in mutually catalytic noncovalent assemblies. *PNAS* 97(8):4112–4117, 2000. doi:10.1073/pnas.97.8.4112
28. R. Sienkiewicz. *The particle method for simulation of self-organization phenomena.* PhD thesis, Gdańsk, 2010. https://pbc.gda.pl/Content/12854/phd_sienkiewicz_rafal.pdf
