.PHONY: all check audit examples paper
all: check audit examples paper signals signals-pdf frontier frontier-pdf structure structure-pdf search search-pdf tilt tilt-pdf transitions profiles subsets deletion branches antidiagonal last repair simultaneous merge lines support distance dense strata order parallel powers phase chain thinning product spread interpolation

check:
	@mkdir -p tmp
	python3 certify.py > tmp/checks.txt
	diff -u checks.txt tmp/checks.txt

audit:
	@mkdir -p tmp
	python3 crosscheck.py > tmp/audit.txt
	diff -u audit.txt tmp/audit.txt

examples:
	@mkdir -p tmp
	python3 paley.py > tmp/paley.txt
	diff -u paley.txt tmp/paley.txt

paper:
	@mkdir -p tmp/pdfs output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=tmp/pdfs paper.tex > tmp/pass1.txt
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=tmp/pdfs paper.tex > tmp/pass2.txt
	cp tmp/pdfs/paper.pdf output/pdf/paper.pdf

.PHONY: signals signals-pdf
signals:
	@mkdir -p tmp
	python3 channel.py > tmp/channel.txt
	diff -u channel.txt tmp/channel.txt
	python3 cascade.py > tmp/cascade.txt
	diff -u cascade.txt tmp/cascade.txt
	python3 diagnostics.py > tmp/diagnostics.txt
	diff -u diagnostics.txt tmp/diagnostics.txt
	python3 independent902.py > tmp/independent902.txt
	diff -u independent902.txt tmp/independent902.txt

signals-pdf:
	@mkdir -p tmp/pdfs output/pdf
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=tmp/pdfs cascade.tex > tmp/signal1.txt
	pdflatex -halt-on-error -interaction=nonstopmode -output-directory=tmp/pdfs cascade.tex > tmp/signal2.txt
	cp tmp/pdfs/cascade.pdf output/pdf/cascade.pdf

.PHONY: frontier frontier-pdf
frontier:
	@mkdir -p tmp
	python3 frontier.py > tmp/frontier.txt
	diff -u frontier.txt tmp/frontier.txt

frontier-pdf:
	@mkdir -p tmp/pdfs output/pdf
	@set -e; for name in noise blocks obstructions; do \
		for pass in 1 2 3; do \
			pdflatex -halt-on-error -interaction=nonstopmode -output-directory=tmp/pdfs $$name.tex > tmp/$$name-$$pass.txt; \
		done; \
		cp tmp/pdfs/$$name.pdf output/pdf/$$name.pdf; \
	done

.PHONY: structure structure-pdf
structure:
	@mkdir -p tmp
	python3 structure.py > tmp/structure.txt
	diff -u structure.txt tmp/structure.txt

structure-pdf:
	@mkdir -p tmp/pdfs output/pdf
	@set -e; for name in equilibrium rank strategy; do \
		for pass in 1 2 3; do \
			pdflatex -halt-on-error -interaction=nonstopmode -output-directory=tmp/pdfs $$name.tex > tmp/$$name-$$pass.txt; \
		done; \
		cp tmp/pdfs/$$name.pdf output/pdf/$$name.pdf; \
	done

.PHONY: search search-pdf
search:
	@mkdir -p tmp
	python3 search.py > tmp/search.txt
	diff -u search.txt tmp/search.txt

search-pdf:
	@mkdir -p tmp/pdfs output/pdf
	@set -e; for name in stars teams; do \
		for pass in 1 2 3; do \
			pdflatex -halt-on-error -interaction=nonstopmode -output-directory=tmp/pdfs $$name.tex > tmp/$$name-$$pass.txt; \
		done; \
		cp tmp/pdfs/$$name.pdf output/pdf/$$name.pdf; \
	done

.PHONY: tilt tilt-pdf
tilt:
	@mkdir -p tmp
	python3 tilt.py > tmp/tilt.txt
	diff -u tilt.txt tmp/tilt.txt
	python3 checktilt.py > tmp/checktilt.txt
	diff -u tilt.txt tmp/checktilt.txt
	python3 private.py
	python3 residual.py > tmp/residual.txt
	diff -u residual.txt tmp/residual.txt

tilt-pdf:
	@mkdir -p tmp/pdfs output/pdf
	@set -e; for name in tilt depthtwo; do \
		for pass in 1 2 3; do \
			pdflatex -halt-on-error -interaction=nonstopmode -output-directory=tmp/pdfs $$name.tex > tmp/$$name-$$pass.txt; \
		done; \
		cp tmp/pdfs/$$name.pdf output/pdf/$$name.pdf; \
	done

.PHONY: transitions
transitions:
	@mkdir -p tmp
	python3 transitions.py > tmp/transitions.txt
	diff -u transitions.txt tmp/transitions.txt
	python3 twotest.py > tmp/twotest.txt
	diff -u twotest.txt tmp/twotest.txt
	python3 positive.py > tmp/positive.txt
	diff -u positive.txt tmp/positive.txt
	python3 two.py > tmp/two.txt
	diff -u two.txt tmp/two.txt

.PHONY: profiles
profiles:
	@mkdir -p tmp
	python3 profiles.py > tmp/profiles.txt
	diff -u profiles.txt tmp/profiles.txt

.PHONY: subsets
subsets:
	@mkdir -p tmp
	python3 subsets.py > tmp/subsets.txt
	diff -u subsets.txt tmp/subsets.txt

.PHONY: deletion
deletion:
	@mkdir -p tmp
	python3 deletion.py > tmp/deletion.txt
	diff -u deletion.txt tmp/deletion.txt

.PHONY: branches
branches:
	@mkdir -p tmp
	python3 branches.py > tmp/branches.txt
	diff -u branches.txt tmp/branches.txt
	python3 real.py > tmp/real.txt
	diff -u real.txt tmp/real.txt

.PHONY: antidiagonal
antidiagonal:
	@mkdir -p tmp
	python3 antidiagonal.py > tmp/antidiagonal.txt
	diff -u antidiagonal.txt tmp/antidiagonal.txt

.PHONY: last
last:
	@mkdir -p tmp
	python3 last.py > tmp/last.txt
	diff -u last.txt tmp/last.txt

.PHONY: repair
repair:
	@mkdir -p tmp
	python3 repair.py > tmp/repair.txt
	diff -u repair.txt tmp/repair.txt

.PHONY: simultaneous
simultaneous:
	@mkdir -p tmp
	python3 simultaneous.py > tmp/simultaneous.txt
	diff -u simultaneous.txt tmp/simultaneous.txt

.PHONY: merge
merge:
	@mkdir -p tmp
	python3 merge.py > tmp/merge.txt
	diff -u merge.txt tmp/merge.txt

.PHONY: lines
lines:
	@mkdir -p tmp
	python3 lines.py > tmp/lines.txt
	diff -u lines.txt tmp/lines.txt

.PHONY: support
support:
	@mkdir -p tmp
	python3 support.py > tmp/support.txt
	diff -u support.txt tmp/support.txt

.PHONY: distance
distance:
	@mkdir -p tmp
	python3 distance.py > tmp/distance.txt
	diff -u distance.txt tmp/distance.txt

.PHONY: dense strata
dense:
	@mkdir -p tmp
	python3 densecheck.py > tmp/densecheck.txt
	diff -u densecheck.txt tmp/densecheck.txt

strata:
	@mkdir -p tmp
	python3 strata.py > tmp/strata.txt
	diff -u strata.txt tmp/strata.txt

.PHONY: order parallel powers
order:
	@mkdir -p tmp
	python3 order.py > tmp/order.txt
	diff -u order.txt tmp/order.txt

parallel:
	@mkdir -p tmp
	python3 parallel.py > tmp/parallel.txt
	diff -u parallel.txt tmp/parallel.txt

powers:
	@mkdir -p tmp
	python3 powers.py > tmp/powers.txt
	diff -u powers.txt tmp/powers.txt

.PHONY: phase
phase:
	@mkdir -p tmp
	python3 phase.py > tmp/phase.txt
	diff -u phase.txt tmp/phase.txt

.PHONY: chain thinning
chain:
	@mkdir -p tmp
	python3 chain.py > tmp/chain.txt
	diff -u chain.txt tmp/chain.txt

thinning:
	@mkdir -p tmp
	python3 thinning.py > tmp/thinning.txt
	diff -u thinning.txt tmp/thinning.txt

.PHONY: product spread
product:
	@mkdir -p tmp
	python3 product.py > tmp/product.txt
	diff -u product.txt tmp/product.txt

spread:
	@mkdir -p tmp
	python3 spread.py > tmp/spread.txt
	diff -u spread.txt tmp/spread.txt

.PHONY: interpolation
interpolation:
	@mkdir -p tmp
	python3 transfercheck.py > tmp/transfercheck.txt
	diff -u transfercheck.txt tmp/transfercheck.txt

.PHONY: spherical paley67 typical
spherical:
	@mkdir -p tmp
	python3 spherical.py > tmp/spherical.txt
	diff -u spherical.txt tmp/spherical.txt

typical:
	@mkdir -p tmp
	python3 typical.py > tmp/typical.txt
	diff -u typical.txt tmp/typical.txt

PALEY67_FLAGS := $(if $(wildcard /Library/Developer/CommandLineTools/SDKs/MacOSX.sdk/usr/include/c++/v1/cstdint),-isystem /Library/Developer/CommandLineTools/SDKs/MacOSX.sdk/usr/include/c++/v1)
paley67:
	@mkdir -p tmp
	$(CXX) $(PALEY67_FLAGS) -O3 -std=c++17 paley67/tau67.cpp -o tmp/tau67
	$(CXX) $(PALEY67_FLAGS) -O3 -std=c++17 paley67/high67.cpp -o tmp/high67
	tmp/tau67 > tmp/tau67.txt
	diff -u paley67/tau67.txt tmp/tau67.txt
	tmp/high67 > tmp/high67.txt
	diff -u paley67/high67.txt tmp/high67.txt
	python3 paley67/forced.py > tmp/forced.txt
	diff -u paley67/forced.txt tmp/forced.txt
	python3 paley67/exchange.py > tmp/exchange.txt
	diff -u paley67/exchange.txt tmp/exchange.txt
	python3 paley67/audit.py > tmp/audit.txt
	diff -u paley67/audit.txt tmp/audit.txt

.PHONY: localstars rates
localstars:
	@mkdir -p tmp
	python3 localstars.py > tmp/localstars.txt
	diff -u localstars.txt tmp/localstars.txt
	python3 coherent.py > tmp/coherent.txt
	diff -u coherent.txt tmp/coherent.txt

rates:
	@mkdir -p tmp
	python3 ratescheck.py > tmp/ratescheck.txt
	diff -u ratescheck.txt tmp/ratescheck.txt

.PHONY: fullstars
fullstars:
	@mkdir -p tmp
	python3 fullstars.py > tmp/fullstars.txt
	diff -u fullstars.txt tmp/fullstars.txt

.PHONY: nonextension
nonextension:
	@mkdir -p tmp
	python3 nonextension.py > tmp/nonextension.txt
	diff -u nonextension.txt tmp/nonextension.txt

.PHONY: original
original:
	@mkdir -p tmp
	python3 original.py > tmp/original.txt
	diff -u original.txt tmp/original.txt

.PHONY: opposite
opposite:
	@mkdir -p tmp
	python3 opposite.py > tmp/opposite.txt
	diff -u opposite.txt tmp/opposite.txt

.PHONY: traces
traces:
	@mkdir -p tmp
	python3 -B traces.py > tmp/traces.txt
	diff -u traces.txt tmp/traces.txt

.PHONY: probes
probes:
	@mkdir -p tmp
	python3 probes.py > tmp/probes.txt
	diff -u probes.txt tmp/probes.txt

.PHONY: subgroups
subgroups:
	@mkdir -p tmp
	python3 -B subgroups.py > tmp/subgroups.txt
	diff -u subgroups.txt tmp/subgroups.txt

.PHONY: cayley
cayley:
	@mkdir -p tmp
	python3 -B cayley.py > tmp/cayley.txt
	diff -u cayley.txt tmp/cayley.txt

.PHONY: weightedprobes
weightedprobes:
	@mkdir -p tmp
	python3 -B weightedprobes.py > tmp/weightedprobes.txt
	diff -u weightedprobes.txt tmp/weightedprobes.txt

.PHONY: affinity
affinity:
	@mkdir -p tmp
	python3 -B affinity.py > tmp/affinity.txt
	diff -u affinity.txt tmp/affinity.txt

.PHONY: coding message
coding:
	@mkdir -p tmp
	python3 -B coding.py > tmp/coding.txt
	diff -u coding.txt tmp/coding.txt

message:
	@mkdir -p tmp
	python3 -B message.py > tmp/message.txt
	diff -u message.txt tmp/message.txt

.PHONY: hyperplanes symmetry
hyperplanes:
	@mkdir -p tmp
	python3 -B hyperplanes.py > tmp/hyperplanes.txt
	diff -u hyperplanes.txt tmp/hyperplanes.txt

symmetry:
	@mkdir -p tmp
	python3 -B symmetry.py > tmp/symmetry.txt
	diff -u symmetry.txt tmp/symmetry.txt

.PHONY: counts
counts:
	@mkdir -p tmp
	python3 -B counts.py > tmp/counts.txt
	diff -u counts.txt tmp/counts.txt

.PHONY: blockers
blockers:
	@mkdir -p tmp
	python3 -B blockers.py > tmp/blockers.txt
	diff -u blockers.txt tmp/blockers.txt

.PHONY: tags
tags:
	@mkdir -p tmp
	python3 -B tags.py > tmp/tags.txt
	diff -u tags.txt tmp/tags.txt

.PHONY: strengths
strengths:
	@mkdir -p tmp
	python3 -B strengths.py > tmp/strengths.txt
	diff -u strengths.txt tmp/strengths.txt

.PHONY: paired
paired:
	@mkdir -p tmp
	python3 -B paired.py > tmp/paired.txt
	diff -u paired.txt tmp/paired.txt
	python3 -B pairlimit.py > tmp/pairlimit.txt
	diff -u pairlimit.txt tmp/pairlimit.txt

.PHONY: directions
directions:
	@mkdir -p tmp
	python3 -B directions.py > tmp/directions.txt
	diff -u directions.txt tmp/directions.txt

.PHONY: guards
guards:
	@mkdir -p tmp
	python3 -B guards.py > tmp/guards.txt
	diff -u guards.txt tmp/guards.txt

.PHONY: tables
tables:
	@mkdir -p tmp
	python3 -B tables.py > tmp/tables.txt
	diff -u tables.txt tmp/tables.txt

.PHONY: three
three:
	@mkdir -p tmp
	python3 -B three.py > tmp/three.txt
	diff -u three.txt tmp/three.txt

.PHONY: matched
matched:
	@mkdir -p tmp
	python3 -B matched.py > tmp/matched.txt
	diff -u matched.txt tmp/matched.txt

.PHONY: teammarks
teammarks:
	@mkdir -p tmp
	python3 -B teammarks.py > tmp/teammarks.txt
	diff -u teammarks.txt tmp/teammarks.txt

.PHONY: active
active:
	@mkdir -p tmp
	python3 -B active.py > tmp/active.txt
	diff -u active.txt tmp/active.txt

.PHONY: overlap
overlap:
	@mkdir -p tmp
	python3 -B overlap.py > tmp/overlap.txt
	diff -u overlap.txt tmp/overlap.txt

.PHONY: profile
profile:
	@mkdir -p tmp
	python3 -B profile.py > tmp/profile.txt
	diff -u profile.txt tmp/profile.txt

.PHONY: whole
whole:
	@mkdir -p tmp
	python3 -B whole.py > tmp/whole.txt
	diff -u whole.txt tmp/whole.txt

.PHONY: guardmaps
guardmaps:
	@mkdir -p tmp
	python3 -B guardmaps.py > tmp/guardmaps.txt
	diff -u guardmaps.txt tmp/guardmaps.txt

.PHONY: slice
slice:
	@mkdir -p tmp
	python3 -B slice.py > tmp/slice.txt
	diff -u slice.txt tmp/slice.txt

.PHONY: triples
triples:
	@mkdir -p tmp
	python3 -B triples.py > tmp/triples.txt
	diff -u triples.txt tmp/triples.txt

.PHONY: spectral
spectral:
	@mkdir -p tmp
	python3 -B spectral.py > tmp/spectral.txt
	diff -u spectral.txt tmp/spectral.txt

.PHONY: switch
switch:
	@mkdir -p tmp
	python3 -B switch.py > tmp/switch.txt
	diff -u switch.txt tmp/switch.txt

.PHONY: duo
duo:
	@mkdir -p tmp
	python3 -B duo.py > tmp/duo.txt
	diff -u duo.txt tmp/duo.txt

.PHONY: reversals
reversals:
	@mkdir -p tmp
	python3 -B reversals.py > tmp/reversals.txt
	diff -u reversals.txt tmp/reversals.txt

.PHONY: lift
lift:
	@mkdir -p tmp
	python3 -B lift.py > tmp/lift.txt
	diff -u lift.txt tmp/lift.txt

.PHONY: grouped
grouped:
	@mkdir -p tmp
	python3 -B grouped.py > tmp/grouped.txt
	diff -u grouped.txt tmp/grouped.txt

.PHONY: classes
classes:
	@mkdir -p tmp
	python3 -B classes.py > tmp/classes.txt
	diff -u classes.txt tmp/classes.txt

.PHONY: layers
layers:
	@mkdir -p tmp
	python3 -B layers.py > tmp/layers.txt
	diff -u layers.txt tmp/layers.txt

.PHONY: tree
tree:
	@mkdir -p tmp
	python3 -B tree.py > tmp/tree.txt
	diff -u tree.txt tmp/tree.txt

.PHONY: forest
forest:
	@mkdir -p tmp
	python3 -B forest.py > tmp/forest.txt
	diff -u forest.txt tmp/forest.txt

.PHONY: cluster
cluster:
	@mkdir -p tmp
	python3 -B cluster.py > tmp/cluster.txt
	diff -u cluster.txt tmp/cluster.txt

.PHONY: kblock
kblock:
	@mkdir -p tmp
	python3 -B kblock.py > tmp/kblock.txt
	diff -u kblock.txt tmp/kblock.txt

.PHONY: kblockdet
kblockdet:
	@mkdir -p tmp
	python3 -B kblockdet.py > tmp/kblockdet.txt
	diff -u kblockdet.txt tmp/kblockdet.txt

.PHONY: kblockcover
kblockcover:
	@mkdir -p tmp
	python3 -B kblockcover.py > tmp/kblockcover.txt
	diff -u kblockcover.txt tmp/kblockcover.txt

.PHONY: bias
bias:
	@mkdir -p tmp
	python3 -B bias.py > tmp/bias.txt
	diff -u bias.txt tmp/bias.txt

.PHONY: projection
projection:
	@mkdir -p tmp
	python3 -B projection.py > tmp/projection.txt
	diff -u projection.txt tmp/projection.txt

.PHONY: threshold
threshold: bias projection kblock kblockdet kblockcover

.PHONY: netbias
netbias:
	@mkdir -p tmp
	python3 -B netbias.py > tmp/netbias.txt
	diff -u netbias.txt tmp/netbias.txt

.PHONY: sitecode
sitecode:
	@mkdir -p tmp
	python3 -B sitecode.py > tmp/sitecode.txt
	diff -u sitecode.txt tmp/sitecode.txt

.PHONY: stability
stability:
	@mkdir -p tmp
	python3 -B stability.py > tmp/stability.txt
	diff -u stability.txt tmp/stability.txt

.PHONY: uniform
uniform:
	@mkdir -p tmp
	python3 -B uniform.py > tmp/uniform.txt
	diff -u uniform.txt tmp/uniform.txt

.PHONY: planted
planted:
	@mkdir -p tmp
	python3 -B planted.py > tmp/planted.txt
	diff -u planted.txt tmp/planted.txt

.PHONY: copies
copies:
	@mkdir -p tmp
	python3 -B copies.py > tmp/copies.txt
	diff -u copies.txt tmp/copies.txt

.PHONY: packings
packings:
	@mkdir -p tmp
	python3 -B packings.py > tmp/packings.txt
	diff -u packings.txt tmp/packings.txt

.PHONY: batches
batches:
	@mkdir -p tmp
	python3 -B batches.py > tmp/batches.txt
	diff -u batches.txt tmp/batches.txt
