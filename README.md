# The Silver Twins

**Two test parts weigh 33.51 g each. They balance and spin alike. One has 1.68 g of material in the wrong place.** How can an inspector catch the defect without opening either part?

[Try the factory example](https://silver-twins.richsilver.chatgpt.site/) · [Read the seven-page paper](The-Silver-Twins.pdf) · [Inspect the factory calculation](factory.py)

Imagine an ideal scan that records the mass behind each point. Add the values and the parts tie. Give the center and rim more weight and the defect shows up. Both parts can shift together by as much as 0.05 mm without changing the difference.

| How the scan is weighted | Uniform part | Layered part | Difference |
| --- | ---: | ---: | ---: |
| Count everything equally | 33.5103 g | 33.5103 g | 0 g |
| Favor the rim | 13.3374 g | 13.3374 g | 0 g |
| Favor the center and rim | 10.4944 g | 10.1203 g | 0.3741 g |

Only the first row measures total mass. The others are weighted scores in grams. The factory script models two 40 mm spheres. The denser band in one exactly offsets deficits at its center and edge.

## What the paper proves

Choose one continuous weighting between zero and one. Require that the difference in readings stay unchanged under every allowed shared shift, for the full-size pair and all smaller copies. For this family of layered objects, the paper derives the largest possible contrast and shows how to attain it. If the detector only needs to work for one fixed size, the proof shows a stronger weighting exists.

The question grew out of silver collecting. Two model ornaments can weigh exactly the same, have identical sterling surfaces and produce the same gravitational field everywhere outside. Their fine silver content can still differ by **255.92 g**. This is the maximum gap for the mass, dimensions and three materials specified in the paper.

The silver example uses 100 internal boundaries. By spherical symmetry, 100 independent radial equations suffice to match all 1,353,400 Cartesian mass moments through degree 199. An integer calculation proves an exact solution exists within `10^-100` of every supplied normalized radius in the same vector.

## Reproduce the results

Use Python 3.9 or newer from this directory. Everything runs locally with the standard library.

```sh
python factory.py
python result.py
python simulate.py
python -m unittest -v
```

- [factory.py](factory.py) computes the table and checks how well the test separates the two parts if each moves independently within the specified range.
- [result.py](result.py) checks the three silver constructions and uses rational bounds to certify the 100-interface contrast between 0.931876655228 and 0.931876655229 g.
- [simulate.py](simulate.py) integrates the projected chord lengths directly. The difference stays at 0.9318766552 g under the specified shared shifts and common blur. Moving the layered core alone by 50 micrometers changes it to 0.9306837420 g.
- [test_research.py](test_research.py) runs seven checks, including deliberately changing one digit of a radius and confirming the certificate rejects it.

### Regenerate the silver solution

The text files list normalized radii, in increasing order, with 200 decimal places. The solver uses decimal Newton iteration. The integer verifier can check its output independently.

```sh
python -c "from pathlib import Path; from solve import solve; Path('regenerated.txt').write_text(chr(10).join(solve(100)), encoding='ascii')"
python verify.py regenerated.txt
```

Run `python verify.py` to check all three supplied vectors without running the solver. The certificate only establishes uniqueness inside the verified box.

## Scope

These are mathematical examples and simulations. A real scanner responds to materials, resolution, noise and calibration. The results do not establish that an instrument can detect an arbitrary defect or assay an antique. The contrast ratio in the paper compares two weightings of the same ideal data and says nothing by itself about noise performance.

The [paper](The-Silver-Twins.pdf) gives the derivation, prior work and limitations. The factory example is a separate, simpler application. This research was developed with GPT-6.3 Astra and is open to scrutiny. Publication priority has not been established.
