"""The version of the package: its number, and for each version the digest of its code and what it changed.

A result names the version that made it. Two results under one number were made by one code: `check` raises when a file
of the package is not the one that its number was given to. So a change of the package is a new number here, with the
digest of the changed code and a line for each thing that it changed.

    python -m twinfit.version        the number, and the digest of the code as it stands

Nothing here is run to make a result: a new number alone moves none.
"""
from __future__ import annotations

import hashlib
from pathlib import Path

__version__ = "0.2.12"

VERSIONS = {
    "0.0.2.dev0": {"digest": "fd5bae3ecf4e99de29c84a71083d6f0dd1463b96536e93887f74abc4af644c27", "changes": ("the package as it was first taken from its development repository",)},
    "0.0.3": {"digest": "b374c06e2d7ead04d50e8897b7cbddfecf57a8ccb323cab3386a59457ee52008", "changes": ("its changes in the history of the repository",)},
    "0.0.4.dev1": {"digest": "f41aa7be16461c59fe5364e77ecd610028bd679a8c8c3aad2b7a78c713ca9438", "changes": ("its changes in the history of the repository",)},
    "0.0.4.dev2": {"digest": "0a60c375b3f961a04750a8f84649dd1e68fbdc6ddc83e268f741d0e25ec712b2", "changes": ("its changes in the history of the repository",)},
    "0.0.4.dev3": {"digest": "5669799cae049582e7d279de8e6a50691d433cbe8144ff4a277457f9909de57a", "changes": ("its changes in the history of the repository",)},
    "0.0.4.dev4": {"digest": "2f6e329b1d881a1efea2508053de20d68787606e130f75886d7575b292a57024", "changes": ("its changes in the history of the repository",)},
    "0.0.4.dev5": {"digest": "451c7dc819c37fea5296483251888eef1260d9d2245d72bfb3b599e1377ac779", "changes": ("its changes in the history of the repository",)},
    "0.0.4.dev6": {"digest": "3ffeabd9667f37437d71df7fad93b5385227fba4936a70af25593f23ce2d468a", "changes": ("its changes in the history of the repository",)},
    "0.0.4.dev7": {"digest": "39da86bec27677ac45e1abbb64df420ba8ab345102bd286884b7b9aced62463f", "changes": ("its changes in the history of the repository",)},
    "0.0.4.dev8": {"digest": "c1f88eb509aab429263e5598327f4433ced1d55dd2ad61bd69c4634c565c3f9d", "changes": ("its changes in the history of the repository",)},
    "0.0.4.dev9": {"digest": "8f4cef5e09e7062ba2ab9cbf31cdd24efdc8d7ae45272d20e4ce17491dc82e1c", "changes": ("its changes in the history of the repository",)},
    "0.0.4.dev10": {"digest": "fdbf2365eb0ba79c7b053fa369d25656b8a9089ccda7475815dc1638d9e561d3", "changes": ("its changes in the history of the repository",)},
    "0.0.4.dev11": {"digest": "93f443f4ee04f82dcb747e78b3401cc189a9861702afbb861d6cb783c779a32f", "changes": ("its changes in the history of the repository",)},
    "0.0.4.dev12": {"digest": "6b09d71a5bf7b6da3a455c4dca67a916ba3c3b98039ae4f43bf30f91322b9c23", "changes": ("its changes in the history of the repository",)},
    "0.0.4.dev13": {"digest": "fb7d579986f23841ac9811b313c5e4f5238f02dd3d6999f08258ddd16f4eadf2", "changes": ("its changes in the history of the repository",)},
    "0.0.4.dev14": {"digest": "9106fa39d63f29fcd4ca384297320a3768432be3c4db2201d8ecda50bff60307", "changes": ("its changes in the history of the repository",)},
    "0.0.4.dev15": {"digest": "2d065289d798fbc50e2faa7d9b60bbfa2dbf7dd03b6ca88c19f889d9fe35da3f", "changes": ("its changes in the history of the repository",)},
    "0.0.4.dev16": {"digest": "315d080d33c154129edd095252052cb38259b99e944b5560f0680bede3a7e575", "changes": ("its changes in the history of the repository",)},
    "0.0.4.dev17": {"digest": "974025b9dac0454d5ac99f75da84ae1eb35dc8a0921798aebf1d1ed27cdac549", "changes": ("its changes in the history of the repository",)},
    "0.0.4.dev18": {"digest": "14d63926c1a375a0ae09f94af8a97faa457a3c80231f2a941cf9bce218ba6f47", "changes": ("its changes in the history of the repository",)},
    "0.0.4.dev19": {"digest": "9ceb819feddcc78de95cb2aae3da172b3b4f51eee6242dd4bd72e42e69fa91cb", "changes": ("its changes in the history of the repository",)},
    "0.0.4.dev20": {"digest": "81cd13ebe170211b0687081bcfb4458ff64e3a34044209410ba0923d780c7d4a", "changes": ("its changes in the history of the repository",)},
    "0.0.4.dev21": {"digest": "b86c72cee79336e5fa1968b0990f29026234ed2517dbd6e30acee2b65a969974", "changes": ("its changes in the history of the repository",)},
    "0.0.4.dev22": {"digest": "8d11944fa6a4f2b7771d5213c376aa8b1e7775290a83aa4b461ff04fc30440ae", "changes": ("its changes in the history of the repository",)},
    "0.0.4.dev23": {"digest": "4d02f28a55c669e923b986775b8fe6bb58db79cd474f5af98003c940478bef0c", "changes": ("its changes in the history of the repository",)},
    "0.0.4.dev24": {"digest": "e638ed170f03bdc90f63a0454b221f17a14b8ee322b6d827b00023acc04e94fe", "changes": ("its changes in the history of the repository",)},
    "0.0.4.dev25": {"digest": "47e76137eae7f1f26d44002bd2c038222f8903193c9add05dab500830df6ea56", "changes": ("its changes in the history of the repository",)},
    "0.0.4.dev26": {"digest": "0d9aaaf55ed12a2cfe2ddc5cbe4010b07effbe486238e87b9a8d3e3349ce6f35", "changes": ("its changes in the history of the repository",)},
    "0.0.4.dev27": {"digest": "edc23ab825453107e39b37ca6dd396d94da824930fa8e85fb190923aff311b35", "changes": ("its changes in the history of the repository",)},
    "0.0.5rc1": {"digest": "1a7a624f6b6ad8692dffb462dfa3f502e4ccc02366f3b72aebd8abe1da3ba598", "changes": ("its changes in the history of the repository",)},    "0.0.5rc2": {"digest": "c11850e921f22a96058534a4dddb23faeb154a0a40108beaa50b14fc4985eb8f", "changes": ("its changes in the history of the repository",)},    "0.0.5rc3": {"digest": "83e3bd837fb86b617a3f25a9d4532d1cc6d0c42fe7d02b9fa6db1b9bbdcc2efb", "changes": ("its changes in the history of the repository",)},    "0.0.5rc4": {"digest": "1f84a5154d38fd164cee06c08465cf6afeeed6af4955300d9b91cb4a255f6364", "changes": ("its changes in the history of the repository",)},    "0.0.5rc5": {"digest": "1386dde6991a2096fc52653314b87dacc5a2c17b78ab1a0f9c43db158bb5b0c3", "changes": ("its changes in the history of the repository",)},    "0.0.5rc6": {"digest": "3654b692d3bfb90ebf589c383d075b4ac31e3aee97d7f9905af4f7f5908e3cce", "changes": ("its changes in the history of the repository",)},    "0.0.5rc7": {"digest": "45d54e9fe4011413cf1dccc4c00bbf538c779af26816888a84ceb52ad84e7721", "changes": ("its changes in the history of the repository",)},    "0.0.5": {"digest": "12bf2884930573dacb136b8bd09831b420daed25761fc74bc85f9a7e024aa120", "changes": ("its changes in the history of the repository",)},    "0.0.6": {"digest": "f5b04d81fdfad2ee8495a848712d69b24ccad5beb3509748538928c819ce6cc8", "changes": ("its changes in the history of the repository",)},    "0.0.7": {"digest": "2bc416d2103e99650cf0dad239ced7d91416af35cb6266053bc69b475cf7ef8a", "changes": ("the first version uploaded to PyPI, on 2026-10-18, its changes in the history of the repository",)},    "0.0.8": {"digest": "5c9aad8b6ad77819ff347bd96bb6b1b52ee00594d69dc37f92a9e5c6fb5ecd74", "changes": ("its changes in the history of the repository",)},
    "0.0.9": {"digest": "442856e113ac26ce2896ceed74d61b31b903575c613871b1234b3885e1d4abe9", "changes": ("its changes in the history of the repository",)},
    "0.0.10": {"digest": "e877f54e2f976c509c80fe125b810915cf1fceb5c4708053570551e203993acc", "changes": ("its changes in the history of the repository",)},
    "0.1.0rc1": {"digest": "8b962d10e370c1ff7b8768b779edd8bcd1b1d6b7d6098d0b5e05bee48016d457", "changes": ("its changes in the history of the repository",)},
    "0.1.0rc2": {"digest": "fa233e61e723c2553651ad816ae821a7e44c8d3ea66efccaacc8ae6463156442", "changes": ("its changes in the history of the repository",)},
    "0.1.0rc3": {"digest": "12224222cbb750f1b3c8d441e659638d0ced1abf418307f265937707ab3e2d1b", "changes": ("its changes in the history of the repository",)},
    "0.1.0rc4": {"digest": "f673af269c3568ca5a14839b0047b8fed1366236165876b5ecfe4a39629f4c4f", "changes": ("its changes in the history of the repository",)},
    "0.1.0rc5": {"digest": "c801f6577ff03c28fab5e15584a49c16bb35d90e1f57a55e454ab13f1cd54f6c", "changes": ("its changes in the history of the repository",)},
    "0.1.0rc6": {"digest": "6c7c1ec0935ec61901f2915bac76f207966473f3901d0473a8aa4fba03ae7298", "changes": ("its changes in the history of the repository",)},
    "0.1.0rc7": {"digest": "d8745966ba7a84383302ef2f28ff5fdec418baab8617c2cca2e6f26295bd1c1e", "changes": ("its changes in the history of the repository",)},
    "0.1.0rc8": {"digest": "193331f64ee77f35f2359bedb40bcbf1e49d7f4883b26b2d1ef9c73531497801", "changes": ("its changes in the history of the repository",)},
    "0.1.0rc9": {"digest": "25caccc3b73ed84c361288609996c3665d5540192e26f04ba2995ec76097c309", "changes": ("its changes in the history of the repository",)},
    "0.1.0rc10": {"digest": "ae060c5b80116ac772e78f070f7c8ad97c0a9cfa8eca731b5b58f05e67176d7c", "changes": ("its changes in the history of the repository",)},
    "0.1.0rc11": {"digest": "42704ebbb260543d29ccf661404526ea83e77e1d11222f839394949aae76aa94", "changes": ("its changes in the history of the repository",)},
    "0.1.0rc12": {"digest": "421a1cc02109fc3caecc9a0aa6f850f077b141f14216fccdbc5a73b8e70fbd93", "changes": ("its changes in the history of the repository",)},
    "0.1.0rc13": {"digest": "d42b3ddec279ce340b95db4f803c55ff4c9c55540e93b2ae6575d05c6c8f5e79", "changes": ("its changes in the history of the repository",)},
    "0.1.0rc14": {"digest": "c69de10bbeea665ad9f21fa6a42e5ab0f4095d7971a0154dba3f74cb0a9479b0", "changes": ("its changes in the history of the repository",)},
    "0.1.0rc15": {"digest": "d97467b40b48294321799f51285bd75e4b23c11425f2083c125445240cef2c92", "changes": ("its changes in the history of the repository",)},
    "0.1.0rc16": {"digest": "4c0646da8475a2f658f26e275a7fd78a61d7e655f7e338eff0c7639020e3ac6e", "changes": ("its changes in the history of the repository",)},
    "0.1.0rc17": {"digest": "5bb42523524d12a723deddf665d79f6aa18d9a11cbf221fd2bec3e23abe386c8", "changes": ("its changes in the history of the repository",)},
    "0.1.0rc18": {"digest": "71e3aa314498a35f2389c28b6a693f5f704d9b2ddb76638a6ddfe225d6d98ff6", "changes": ("its changes in the history of the repository",)},
    "0.1.0rc19": {"digest": "4cab381e8abac0c496b0c01368f4c3870d36a85378c4919e92e3ab20ada1be60", "changes": ("its changes in the history of the repository",)},
    "0.1.0rc20": {"digest": "a3fb8839293a4bc03c1fe2ea3b8e209b120762e78dca38ef2c673d9b087b6bc9", "changes": ("its changes in the history of the repository",)},
    "0.1.0rc21": {"digest": "a6950ad556c71b1e79a7576caf20ce8accb5b95a96d288c3a55c3693ff79f25d", "changes": ("its changes in the history of the repository",)},
    "0.1.0rc22": {"digest": "3e3974cea990ae15a50a868adac9d3a3a6d5f1d9a8708a87201d81cf62ad705f", "changes": ("its changes in the history of the repository",)},
    "0.1.0": {"digest": "69ad600bd6aad534a20f9a0359ec408ce36a4217659708365b25195c5c5e56be", "changes": (
        "0.1.0rc22 with the repairs that two blind readings asked for: the tie of places defined in the tutorial, one rule of the noise on the card, the template, the tutorials and the brief, the brief's one sentence at the end of a path, `wait` waiting for the visual log, and the line of the chi square saying that a right model gives 1",
        "the documents in American English, but for the answers that the report prints, which keep their spelling, each long page opening with what it builds on and what it leaves to another page, and each slide of the tutorial with a caption",
        "the README says what the package was measured to do, its false alarm at the default of 30 sets among it, and the systems it runs on",
        "the gallery of other fields written again at this code",
        "the findings of two readings: `wait` reads the lock of the loop command, held to the end of its process, says what a run left on the disk, gives a loop started a moment before ten seconds to take its lock, and counts the marker of the drawing of the visual log only while its process lives, and `wait DIR` refuses a path that is no folder",
        "the README gives its measured shares as a list, the place as the report's own on the same records without noise, the setting, the share at half the twin's size, the false alarm at 100 sets beside the default and the gallery by question, says what pip does with an older numpy and on which systems an older numpy is slower, and says its readiness",
        "the card names the briefing of the researcher, the tutorial gives the gain in chi square as the code computes it, the shapes as a blind report prints them and a run in the background with `nohup`, the manual's last paragraph says what the loop reads, and the caption of the recorded case says its answer just past its line",
        "the brief's last sentence says on how many sets it was read and what may follow, its band of a right model is the ± of one standard deviation, the report's hint on an asymmetry names no cause, and `python -m twinfit --version` prints the number",
        "the README says that its blind agents ran 0.1.0rc22 and names a byte order mark, the skill runs the loop as the card does, `python -m twinfit guide agent-tutorial` prints the tutorial for an agent, whose section 11 says where the five steps of a term stand, and the template says what the loop does with no model",
    )},
    "0.1.0.post1.dev1": {"digest": "9547e1b3d2c45de6d035385c99eb0403541080e318366e3220cd0b51c6e9a11b", "changes": (
        "the code of 0.1.0 with pages alone, the bus test: CONTINUING.md, the page of a researcher who takes the work over, and the README's section that names the public repository, where the bench of the shares stands with its programs, tables and kept rows, the reader of the criteria and the pages of the validation, the roadmap and the decisions",
        "the README says that the author read the package on the recorded curves of the author, which its purpose denied, and that the wheel of 0.1.0 passed its two blind agents with no block: the mislead of the first blind researcher of the bus test",
        "pyproject.toml names the source, the first page and the history of the versions, and ships CONTINUING.md",
    )},
    "0.1.0.post1.dev2": {"digest": "932795d0a21de03f495bf1450c98914671a7555ad7c1ad38f02b6f729dbfde6f", "changes": (
        "the repairs of the second blind researcher of the bus test: the README says that the twin draws the law of noise that the description gives the records, where it said their noise, and where uv and matplotlib keep their files, the tutorial is written again at this number, so that its check passes on the wheel as the first page says",
    )},
    "0.1.0.post1.dev3": {"digest": "e66c855b65e43e300e6e5ab74feb9e6f88d20eea00d8955928146cd2082327ca", "changes": (
        "the repairs of the third blind researcher of the bus test: in pages alone: the README says that the shares were counted on synthetic sets of a model of five terms, which the word twin no longer names, and which of its values were fitted, held or taken from the literature, the roadmap defines the statistic of the small term from `twinfit.linear.Linear` and carries the two code repairs to 0.1.1, and the pages say what each check of the bench compares",
    )},
    "0.1.0.post1.dev4": {"digest": "1ce13e6689dfa528765ff7dc1fd8f39189c08c5916c9550635f89fcbb3f15425", "changes": (
        "the README, CONTINUING.md, RUBIDIUM.md and the pages of the public repository written again in plain prose for their reader: the Purpose says that the data are read first and the physics named after, its places and kinds examples of what the statistics read, the README marks the two shares outside their thresholds, names the kept rows of three counts and points to the real case of guide rubidium, and the repairs of the fourth blind researcher are in pages alone, among them the roadmap's symbol of the kernel's decay length, the program of the small term and the definition of α, the decisions page's laser noise values, and the files not shipped in the bench guide",
    )},
    "0.1.0.post1.dev5": {"digest": "23725def0dde950a84b79ac16a419dab383211a1384b691375a747d183c88652", "changes": (
        "the repairs of the fifth blind researcher of the bus test, in pages alone: the README's commands say that the table of terms lacks exponential_width until 0.1.1, the successor's page gives the two fitted values and the meaning of the labels of met.py, the bench guide names the three heights of one trace and the value of each trace fitted alone beside the one value, the decisions page numbers the criteria and says which order is followed, and the page of the real case says how the loop starts on its project and how long it takes",
    )},
    "0.1.0.post1": {"digest": "0c31d394146bd022740ad29c8b63d08bbc4cffc51292d04e4d0ab16807316f23", "changes": (
        "the code of 0.1.0 with its pages written again for their reader after six blind researchers: a page for a successor, CONTINUING.md, the public repository named with its bench, the Purpose saying that the data are read first and the physics named after, the shares outside their thresholds marked, and the example's description kept as 0.1.0 wrote it, since the count of the gallery hashes it",
    )},
    "0.1.0.post2": {"digest": "c80855e044ab7754a05de3c23c7a0261749b071906c943e3f1def725e3b75ce7", "changes": (
        "the code of 0.1.0 but one sentence of the tutorial's text in tutorial.py (the outflow example gave three of its four values back within their bars, not four), with the pages of 0.1.0.post1 written again for their reader after the seventh blind researcher and the readings of the day: the bus test shipped for a person and for an agent, docs/BUS_TEST.md with its brief and its scorer, RUBIDIUM.md saying one draw for the one-value twin, the successor's page and the decisions naming this one code sentence, and count C11 made again on the same seeds for its digest right after this stamp. 0.1.0.post1 was stamped and built on 2026-10-30 at 05:02, and never uploaded",
    )},
    "0.1.1rc1": {"digest": "4272fbeec564dc9a82275ebbfd9118b0d636754734f0a17c5bd433baa6f09a0f", "changes": (
        "the twin of the real case drawn with one laser noise for its eight curves, `python -m twinfit guide continuing`, the tutorial's check naming the first line that differs, the scan warning of uneven gaps in both branches, the card's stop rule with all four ends of the loop, `along` with `lower` and `upper`, `along` refusing a power other than 1 and 2, and RUBIDIUM.md with the reading of the recorded curves at 100 sets",
    )},
    "0.1.1": {"digest": "b93e170663d88ea9317417565cb2b1b2c5ab5920ef48ec00850a3d7d8b98dd8b", "changes": (
        "0.1.1rc1's code with three repairs, stamped as 0.1.1 after its counts: the thinning writes a thinned curve inside its copy and points the copy's description at it, where it had written where an absolute path pointed, a kind that an example does not draw is refused before its folder is made, and Mechanism's second field is named family in the card and the tutorial as the class names it. The five counts at their second stages (the pointing at 100 draws a case and 200 a right model, the chosen cases, the sign at 200, the convergence turn by turn at 200, the eleven projects at 40) and the small term's count, three of them, the pointing, the chosen cases and the eleven projects, read by `tools/met.py` against the thresholds and written into `docs/VALIDATION.md`",
        "the README's shares and CONTINUING.md's sentence written from the validation page and the tables by a program, three not met at this release, the requirements naming the Python that made the tables and a Linux line for uv, after the eighth bus test, run in the cloud, read the pages at 0.1.0's numbers",
        "the roadmap, the decisions page and the toy's README read again after that run: what version.py holds, the two counts on the Python that made the tables, the draw's minutes on a slower machine, the refusal of toy/again.py naming the digest as its cause",
    )},
    "0.1.2rc1": {"digest": "65c79b4703e4827e665cab7312526914047b807210ccc0de33fab99f9ff7169f", "changes": (
        "the code of 0.1.1 with the pages and tutorials of 0.1.1.post1, which was never stamped, and the help of matrix in __main__.py, a docstring, which said that the command prints the candidates that its readings point to, the kernel of a missing width and a planted line, where it prints what each family reads, the shape of the noise and which statistic sees which law of the noise: a change of code, so a new number and not a post release (the roadmap, rule 1 of section 5), whose docstring moves the digests of the gallery and of the matrix table, which hash the programs of the package whole, and of no other count, the count that hashes every program of the package",
        "the README with the names that the literature of statistics gives the method, the parametric bootstrap, the conditional moment tests and the familywise critical value of the maximum statistic, with their references, a citation and the licence, and pyproject.toml with a link to the tutorial and six keywords, and the misleads of the eighth to tenth readings of the pages repaired",
        "the code of 0.1.1 but its pages and the program that writes the tutorials, tutorial.py, which moves the gallery's digest: the two tutorials, written again by tutorial.py: the tutorial for people opens on a map of its sections and its shortest path, section 1 ends on a table of its words beside their names in the literature of statistics with seven references, every block to write stands under a line that names its file, and section 12 names the ten steps of the agent's turn where it pasted the whole protocol",
        "the tutorial for an agent keeps the line that names each file, gives section 1's table, the first sentence of each section or of each item of its first list where sections 13 and 14 were empty, and the first line that each command prints where it is short, the verdict line of each run of the loop",
        "the card agent/AGENT.md (how a run is started and read, the rule for quoting a value, the line that copies a folder), README.md's shares and CONTINUING.md read again at 0.1.1, and after the tests the option --n among those of loop, the runs at 30 sets said, the copy of section 9 with its command, the form of order and the width under HELD, and after the stamp reading of 9a79f8e6e586 the pages made to agree with each other and with the package",
    )},
    "0.1.2": {"digest": "184908fd9ae87e39f759f3093353c9136a1a5605bd162be82f263b6649f4c19a", "changes": (
        "the code and the pages of 0.1.2rc1, stamped on a reading with no mislead, with its number moved to 0.1.2, which the two tutorials print in their section 2",
        "after the readings of 0.1.2: two sentences of the README and of CONTINUING.md on the count of the eleven projects and on what tools/met.py prints of C11, two sentences of the tutorial on the model that scan fits beside, which holds a term file that says hold at its theory and keeps each other whose fit ends inside its bounds and whose Bayesian criterion falls by more than 2, and runs no twin, two of its section 8 on the levers of the experiment, the third kind of lever that the package draws from the description, a value of an ansatz measured with half its bar, and the setup item that no value of the model reads, which is not measured, and one of the card for an agent, agent/AGENT.md, on the levers of three kinds that the package draws from the description. The tutorial's sentences are written by tutorial.py, which the gallery's digest reads, so the gallery is counted again on the same seeds at the stamp of 0.1.2. The other counts that the criteria read hash code with no docstring and stand. The matrix table, which no criterion reads, hashes the digest of the package with its pages, so its check refuses, as the README and CONTINUING.md say.",
    )},
    "0.1.3rc1": {"digest": "feb3ff4672acc6cb006d7f667681ec74cef9f84dfc21a4a8a9b4f4b540751b0f", "changes": (
        "the twin of the report is drawn from the records themselves: `where.seed_of`, the digest of each record's abscissa, values and standard deviations with the seed 23 beside it, is the seed of `where.where` and `where.twin_sets` when none is given, where the seed 23 was. The same records give the same report, and two sets of records two twins",
        "why: a fixed seed gave every set of records the same 30 vectors of noise, so a level read over many sets was the level of that one set. On the toy's right models at the loop's 30 sets the report alarmed on 0.188 ± 0.025 of 250 draws with the seed 23 and on 0.068 ± 0.016 with a seed for each draw, inside its due, and found a hidden term at a half of the twin's size on 0.290 ± 0.032 of 200, about the 0.32 ± 0.033 that 100 sets find, where the seed 23 found 0.445 ± 0.035",
        "what it gives up: with the seed 23 the report put first, or tied first, more of the places of the toy's hidden terms at their size, 0.765 ± 0.030 of 200 draws against 0.705 ± 0.032, and the place and setting together of one of the toy's terms, 0.64 of 50 against 0.34, while it named the setting alone about as often, 0.725 against 0.745",
        "the tests that held what the seed 23 drew read what they meant: the NMR example's first place the core or the flanks along the temperature (four tests and the tutorial), a planted pedestal's wings first or tied with the flanks, and a periodic term seen first by the records together or by the moments of cosines and sines",
        "the report reads the residuals through eight chi functions, |r|, |r|^1.5, |r|^3, r^4, log(1 + r^2), Huber's, exp(r/2) and exp(-r/2), each averaged over every sample and mapped by `where.ON_THE_SQUARE`, a monotone map that keeps its level, so that near the normal law the four powers grow as the square of the residuals and the others about as fast or slower, where the raw fourth power and exponentials led by their growth alone. The exponentials still grow faster than the square for skewed or heavy tailed residuals, which they are there to weigh, and never beyond the largest residual, and through the plane of position and residual value, the chi square of `losses.grid`, each a reading of the question seen by, judged against the twin like every other (`where.CHI_FUNCTIONS`, `where.residual_plane`). On two glitches in one record the report's reading of the kind is exp(r/2), each excess on the scale of its own reading",
        "the shape that the residuals hold in a place, the direction of a proposal for the model, is freed of what the fit absorbs (`proposals.empirical`, `Linear.visible`): cut to its place and smoothed, it took back a part of the fit's own directions, and its cost on the twin was that part, 2.63 scatters of the width on planted wings, set by the edges of the window and not by the term. Freed, it costs the known parameters nothing at first order, by construction, its gain with the term unchanged, and keeps 0.86 to 0.995 of its norm in its place on the example of NMR. Its line in the report says so: what the residuals show the fit has not absorbed, and the cost of a missing term lies in the part that the fit absorbed, which no residual shows",
        "the chromatography of a model with no shared parameter in its test is drawn at twice its impurity: at the example's own the asymmetry read 4.04 against the twin's line of 4.24, and the test had held by seed 23",
        "not yet changed: the other fixed default seeds of the package, of the admission of a term, the proposals, the bars of the best model and the levels of unsuspected.py, none of them measured",
    )},
    "0.1.3rc2": {"digest": "f9692c92ea085e4d236baaeaed747f6be3b5d415d61cfd86a05e4c104a05dbf9", "changes": (
        "best.md gives, beside the bar of the fit, the combined estimate of every family of statistics that gives one, `best.combined` through `families.together`, with its standard deviation over the fit's, the share of further sets of the twin whose interval holds the value that drew them, and its gap from the fit in the scatter of their difference: a check of the model and not a better value, since under a right model and normal errors no combination scatters less than the fit",
        "the page of each model reads, where an answer stands beyond the twin, each shared parameter five ways before the missing term is named, `unsuspected.before_the_name`, blind: the fit, the combination free of the class of the slow trend, the model with the generic term of the largest gain that the model and the design alone give, that term at first order, and the combination free of it",
        "every Monte Carlo of the package draws its seed from the records that it reads, `seeds.seed_of`, with the function's old seed as the salt beside the digest, where seventeen functions held a fixed default seed, so that a share read over many sets of records is not the share of one set of vectors of noise",
        "the visual log draws the joint fit by sweeps, `log.sweeps_of`: the curves that share every numeric setting of the description but one in one plot, ordered along that one, up to ten curves in a row, with what the fit leaves over the noise drawn above the curves of a sweep and under each curve of a row, and no letter of a slide under 15 points, where each curve stood in a panel of its own and letters of 9 to 14 points were read",
        "a command gives the number of traces for a target bar, `python -m twinfit traces DIR NAME=BAR`, `traces.traces_for`: the times each record is to be taken, from the fit's own bar by the law of independent records, then read on the twin of that design, with the bias that no count of traces takes away where a term is missing",
        "a term of solid physical ground is kept whatever the Bayesian criterion says, `keep = True` in its file, where its fit ends inside its bounds and the twin admits the larger model, and the best model is chosen from it on, as for a term held at its theory, said in the README, the card and the refusal by the criterion",
        "best.md says what the records tell apart, `apart.held_apart`: for shared parameters correlated beyond 0.9, the combinations that the records hold, products of their powers from the eigenvectors of their covariance, each with its bar and its reading on the twin, and each parameter's interval refitted along it beside its bar at first order, with the bar whose scatter on the twin is nearer 1 named for the quote of a parameter, and of a combination its bar, its scatter on the twin or none, by its bias and coverage, of each parameter and each combination, the combinations read from the information so that a direction the records do not hold is named not held, and no bar at first order beyond 0.999, where such a parameter got no bar and no word more",
        "every family on every transformation, `families.wide`: the windows along the abscissa and along the value and the two sides of the logarithm and the reciprocal of the value, of the derivative and of the running integral, and bands of frequency of the cosine and sine transforms, built at first order from any rule by `on_the_value`, `of_the_derivative`, `of_the_integral`, `levels_of` and `frequency_bands`, and the cells of x = g(y) set in the span of the crossings, and the costs of the logarithm and the reciprocal in the span of the chi readings of the residuals, so that 5 cells of 35 stay not built where 17 were. They stand beside the report, which takes a family only where a count measures a power that its own families lack",
        "best.md gives the values in windows, `families.ladder`: the fit read again in windows of growing half width about the centre and off the peak, every sample beyond a half width, `families.beyond`, each estimate set against the fit's by its contrast, the window as an independent variable, so that a term the model lacks shows where it lives by the windows it moves first",
        "the report reads three more shapes, each scored as the others and set against the twin: a periodic structure fixed to the abscissa, in phase from curve to curve, as an instrument's fringes are, beside the one about each centre, a periodic structure on one side of the curves, and a part in quadrature with the line, the Hilbert transform of each fitted curve, `where.shape_candidate`, which the proposals measure too",
        "the report reads a structure in one place and at one scale, a wavelet scan of the residuals, `where.wavelet_best`: a cosine and a sine of one cycle under a Gaussian, at every place half a scale apart and every scale of a ladder, scored as the periodic shapes and set against the twin",
        "the report reads each curve predicted by the fit of the others, `where.left_out`, the cross validation of the joint fit at first order, the rise of each curve's chi square where the shared parameters take the values of the others, set against the twin: a term that changes from curve to curve is read in the curve that the others mispredict",
        "the twin draws each curve's noise correlated as its records hold it, where the description asks `correlated = true` under [noise]: a record carries the AR(1) coefficient of its noise, `Record.correlation`, read by `twin.correlation_of` from the differences of its whitened residuals, and the twin of the report and of the proposals draws it, so that records of an instrument that joins neighbouring samples are judged against their own noise and no longer only thinned by hand",
        "the size of the part in quadrature in each record is read on that record's residuals: its shape is built from each fitted curve, so its own column follows the height by construction, which the tutorial's chromatography read as a share of height with a chi square of 0.0 on 3",
        "the scan of one side of the curves is scored by how far its best side exceeds the other side's best, `where.one_side`, so that a ripple over every curve and a pedestal in both wings, which it named a periodic structure on one side, are the scan of the whole span's, and the shape of the Hilbert transform is named a part in quadrature with the line, since the blind report named a term of the dictionary, dispersive",
        "a model proposal whose shape the records cannot tell from one already proposed, a cosine beyond 0.99, is skipped: on curves of one centre the two frames of a periodic structure took two of the three proposals and left out the slow trend that a pedestal in the wings asks",
        "the chi functions read in windows of position, `where.windowed_chi`: every cost of the residual, the square among them, in every smooth window about the centres at a quarter to two widths, one answer of the report read against the twin, so that a cost gathered in one place, which a sum over every residual spreads thin, stands out",
        "the chi functions read in windows of the residual's value, `where.value_windowed_chi`: every cost, and the count, summed over the whitened residuals in each band of their value against what a normal law gives there, one answer of the report read against the twin, so that a law of the noise wrong in one band, a tail or the core, stands out",
        "the two scans of windows read a family of costs wider than the eight chi functions of the report, `where.WINDOW_COSTS`: the residual to the powers 0.5 and 6 and the redescending costs of Tukey and of Welsch, each scan still one answer",
        "the windows of position read in two frames, about each centre and fixed to the abscissa, the larger kept, so that a cost in one region of an instrument's scan is read where it is, still one answer",
        "the key `correlated` under [noise] read by the description, which refused it, so that `correlated = true` reaches the loop, and twelve sentences of the pages, the docstrings and the log made true of the code again",
        "the tutorial for people, and the one for agents that it writes, give every statistical tool of the package in one table at the end of section 1, what it reads and where its answer stands",
        "the report of each model says where the chi functions in windows read most where they stand beyond the twin, the cost, the place, the scale and the frame, or the band of the value, `loop.windows_said`",
        "the decision slide reads a kept term's criterion only where best.json holds both models, a [noise] table that writes correlated = true alone takes the default law, the traces command prints the standard error of the error that it reads, and eight sentences made true of the code",
        "the decision slides of the log read each model's criterion from its own table and what was kept after it from equations.json, `log.decision_rows`, where best.json, which compares the models from a held or kept term on, left the slides before it saying one model so far, and best.md lists those models first, apart, with eight sentences of the pages and the docstrings made true of the code again",
        "the tutorial for people runs `python -m twinfit traces` on its worked project, half the bar of the width read on the twin of that design, and the first report of the gallery's satellite, whose chi functions in windows of position read most about the line that its first model does not name, two tools that its table named and no worked run showed",
        "the twin of a lever keeps the correlation of each record over the same span of the abscissa on closer samples, `twin.correlation_at`, where it drew twice the samples with the coefficient from sample to sample as it was and bought more than such records do, the line of the windows names its width, the full width at half height, and section 8 says that a proposal reads its change on its twin",
        "the docstring of `unsuspected.level_for_all` says that its sets draw the correlation of a record that carries one, the README says once what best.md adds, and the satellite's sentence of section 13 gives the distance of `second(distance)` in the unit of the abscissa",
    )},
    "0.1.3rc3": {"digest": "2d93e1cea2764921933aba284e4d28e675551dd6080c993ee84afdb858ad0375", "changes": (
        "further statistics: every cost of the residual in cells of position and of the curve's level, `where.gridded_chi`, or of the residual's value, `where.value_gridded_chi`, on a ladder of scales, each cell holding at least eight samples within one scale of its centre",
        "the model fitted again under seven chi functions, `where.chi_fits` through `losses.direct_fit`, the fourth power and the exponentials among them, and each shared parameter's move from the fit by the square read in the spread that a right model gives it, after Hausman (1978)",
        "the largest excursion of each curve's running sum of residuals in the report, `where.running_sum`, the one transform that saw a smaller miss than the readings held before, and the Fourier coefficients and the differences of the residuals beside the report, `where.fourier_chi` and `where.difference_chi`, for a researcher to call",
        "the combined estimate made of the fit and at most four families of least variance at first order whose estimate ends on the records, `best.COMBINED_MOST`: one family whose search did not end left it empty on every draw of the toy",
        "the agent's card at its 450 words with three improvements a turn, each with its non-ideality, its gain on the twin and its physical ground, chosen as `DIR/agent.toml` sets, and the four sections of each turn's page in step H, the tutorials written again on it",
        "the README's section for a model already used for a precision measurement, what the package gives that its chi square does not",
    )},
    "0.1.3rc4": {"digest": "838e8c30ef1f13b86d5df66f5added5152071e43e99908ea297dcee3c5084967", "changes": (
        "each phase of a turn first as one plot in the visual log of every run, the slides of where, the curves, the bars of the parameters fitted, the twin admitted, the fit, what it leaves, the term tried and the decision, `log.slide_place` through `log.slide_chosen`, the decision's strip read by the mean square of each cell, which a sign does not cancel, and section 6 of both tutorials listing the eight phases with the file and the key that hold each phase's number, where the phase made one",
        "a grid of settings readable in the visual log, settings one level where their gap is small against the sweep's own steps, a level bounded by three per cent of the larger of its first value and the value that joins it, named by its median, a merge of levels kept only where it crowds no cell of the grid more than the exact values do, one slide of colour maps for where, a level each, and one plot of lines on a scale of powers of ten for what the fit leaves",
        "the sweeps on real spectra: a sweep's title gives its two ends at three figures, the where slide's two captions kept apart, its family named without what follows its colon where long, and the fit slide's labels sized to their axes, seen on the public CO2 lines",
        "the slides read against their words on the public CO2 lines with HITRAN's: the band of a right model widened where neighbouring residuals correlate, as `chi_said` reads them, and seen on axes of thousands of noises, the letters of a term's own formula left to its file, names of parameters on two lines and told apart, a legend of many records left out, the proposals for the experiment that a slide has no room for whole on a page after it, and the names of axes inside their slides",
    )},
    "0.1.3": {"digest": "00cc5fca1ab7e2acddbcd27fb7eb78d500567e2caf2ea04478e37963cc675bad", "changes": (
        "the code and the pages of 0.1.3rc4, stamped on a reading with no mislead, with its number moved to 0.1.3, which the two tutorials print in their section 2",
        "the shares of 0.1.3 written from the tables of its counts, in the README and in CONTINUING.md: three criteria below their thresholds, the place of a width that grows steeply along a setting, the setting named first, pooled, and what the report puts first on a bench of planted shapes, and the false alarm at the default of 30 sets met, its twin drawn from the records",
        "the two sentences of the tutorials on the false alarm at the default of 30 sets, which said a count of 0.1.2 with the count of 0.1.3 to come, say 0.1.3's own count",
    )},
    "0.2.0": {"digest": "802298ceed6f21d2795b97db0c07a267ff97668b0858c4e99d653998c03bb6cc", "changes": (
        "the code of 0.1.3 and one module added, opt in, `twinfit/groups.py`: a covariate that the description marks `group = true` is read even where it takes two values, a numeric code of two groups of curves, such as two series of recordings. It changes no file that four of the counts ran, so their counts of 0.1.3 stand, their digests and their check unchanged, and the gallery's count, which reads every file of the package, was made again on the code of 0.2.0, but for the table of the benchmark, made at 0.1.1, whose criterion is not read",
        "the count of the grouping reading, `toy/grouping.py` and its rows `toy/grouping.json`, in docs/VALIDATION.md of the repository",
        "the first screen of README.md: what the package does, a figure, the installation, an example in Python and on the command line, and a section on what it cannot do",
        "the history of the versions moved from README.md to CHANGELOG.md of the repository, and the citation to CITATION.cff",
        "two public datasets, the cavity ring-down spectra of four lines of CO2 and the rotation curves of twelve galaxies, each fitted against pass marks committed before the fits and draws that they mark, but for the SPARC mark of the inclination, which came after the real curves' fit. No third party attests the times of the marks, and earlier analyses of both datasets with other models preceded them. The CO2 mark is not met on any line: docs/ANALYSES.md of the repository, named from the first screen",
        "the number 0.2.0, which the two tutorials print in their section 2, and the criterion not read at it named again in CONTINUING.md",
    )},
    "0.2.1": {"digest": "17d321955bc1f8aa3f19304f97268728fd840c31b8c7292fbdf7d2bdadf50223", "changes": (
        "the code of 0.2.0, its comments, docstrings and pages written again without the words of the author's working process, read line by line before the stamp",
        "the kind of a proposal for the experiment written under the key `kind_in_words`, where 0.2.0 wrote `his_kind`, and `proposals.KINDS_IN_WORDS` in place of `proposals.HIS_KINDS`: every reader takes either key",
        "the words of one warning of `plane.py`, of one error message of `losses.py`, of one sentence of the report written by `loop.py`, and of the description of the rubidium example, and slides 4 to 6 of RUBIDIUM.md that name the recorded traces",
        "the version history of the versions up to 0.1.0rc22 cut to their numbers, 0.0.7 named as the first on PyPI",
        "the number 0.2.1, which the two tutorials print in their section 2, and the links of README.md to the tag v0.2.1",
    )},
    "0.2.2": {"digest": "b93333076386c8d6a33faa88857e1ec7b444060a3a9288acb65c9dacc6fbe25a", "changes": (
        "the code of 0.2.1, with a short first page for PyPI and the repository, twinfit/PAGE.md: what the package reports, why a missing effect biases a fit while it hides from its residuals, the method, an example, the measured rates, the installation, the use of AI and the citation",
        "the DOI of every version on Zenodo in the manual's citation and in pyproject's links, and the reason for Python 3.12 on both pages",
        "the number 0.2.2, which the two tutorials print in their section 2",
    )},
    "0.2.3": {"digest": "59e3f24e1f7f61aa2cf0de9d3785a3219d7c7cc259fe3f77f810973ea10b5acd", "changes": (
        "the code of 0.2.2, with the legend of the figure of a model's effects that twinfit/log.py draws placed where its curves leave room, not over their tails",
        "the page docs/analyses/two-atoms on the pair's full fine and Zeeman structure from pairinteraction 2.7.0: the published constants reproduced, its Monte Carlo study made again on that structure, and a model selection over the magnetic field that tells a 1/R3 interaction from a 1/R6 one without the cloud's geometry",
        "the first page, twinfit/PAGE.md, in the standard terms of statistics: simulated realizations, Monte Carlo studies, false-positive and detection rates",
        "the number 0.2.3, which the two tutorials print in their section 2",
    )},
    "0.2.4": {"digest": "a148b347a38e8a1b194667547dc78df22a5b4f36909c3769e89d89247268c54b", "changes": (
        "the code of 0.2.3",
        "the manual, twinfit/README.md, with its result and limits first, one table of rates in the standard terms of statistics, no history of versions, and its references to the rewritten roadmap and decisions",
        "the hand-over page, twinfit/CONTINUING.md, without internal labels, its tables of sources and of criteria in the standard terms",
        "the number 0.2.4, which the two tutorials print in their section 2",
    )},
    "0.2.5": {"digest": "6a5b62759b0ca40406d86a4261e97fd5358d39e3dc5a26becdaf4db3ba19d7da", "changes": (
        "the code of 0.2.4",
        "the first page states how the location rate is scored and its chance level, the manual gives the range of the eight coverage readings, and the hand-over page with them, after a cold read of 0.2.4",
        "the number 0.2.5, which the two tutorials print in their section 2",
    )},
    "0.2.6": {"digest": "44779a07bb5e45a5980884a799a8549293ea90bf91d253ada96636298f5d6411", "changes": (
        "the code of 0.2.5",
        "the first page, twinfit/PAGE.md, written as the repository's README, without the name of a broadening and with a pointer to the README's related work: its status, an example on a published Rydberg pair with what it takes as known and its intervals, the installation before the example, numbered figures with their captions, the familywise critical value, the validation's rates at the sizes of their effects with the false-positive rates after a Bonferroni correction and the target not met named, the use of AI in the third person, the version in the citation and the text of the check's badge",
        "the number 0.2.6, which the two tutorials print in their section 2",
    )},
    "0.2.7": {"digest": "94a0cc3f641828c8c35259a9fd80edb10142a3d9a350b32c7a098d6783d52f9f", "changes": (
        "the code of 0.2.6",
        "the first page, twinfit/PAGE.md, without the example on a Rydberg pair, naming the design calculation for a probe line among the analyses, saying that its example prints the less common of two answers and that a term is kept only when its fit ends inside its bounds, and saying that the familywise critical value is set for a false-positive rate of 5 percent, measured at 5 to 9 percent on seven kinds of null simulations and at 7 to 10 percent on the five right models of a simulated vapor-cell line",
        "the page docs/analyses/two-atoms, which 0.2.1 held and the entries 0.2.3 and 0.2.6 describe, taken out of the repository while it is under revision, its results and the claims that rest on it withdrawn",
        "a comment of twinfit/log.py in the words of the code",
        "the number 0.2.7, which the two tutorials print in their section 2",
    )},
    "0.2.8": {"digest": "2b1e192b6e8f0310c09575c0c4ea3866ad241cf89dd0e854d8c88e21caa5cf62", "changes": (
        "the code of 0.2.7",
        "twinfit/fit.py: an own parameter at a bound is held by the slope of the chi square, as a shared one is, where the sign of the whole unconstrained step had held it and a fit with bounds on the parameters of each curve could end at a point that is not the best inside the bounds and say that it had converged",
        "twinfit/fit.py: shared parameters along a direction on which the scaled normal matrix is singular to the precision of the machine have no bar, where the inverse of a singular matrix gave them a finite one, the others take the bars of the fit with that direction left out, and the degrees of freedom are larger by one for each such direction",
        "twinfit/fit.py: the test of an end reads the inverse of the curvature on the directions that the records fix, where the inverse of a singular matrix could come back with no error and no meaning and a fit of two shared parameters fixed only by their sum said that it had ended at its start",
        "twinfit/fit.py: both tests of an end read the whitened derivatives, where the normal matrix is singular to the machine's precision or, for the second, always, so that a near alias that the records fix is not left out and a fit that has not reached its minimum does not say that it ended",
        "twinfit/fit.py: at every end the derivatives are taken again with a doubled step, and a fit whose whitened columns move by more than 1/TRUST of their length says that it has not ended, `Fit.doubled_step` giving the share, so that a fit whose model bends within the step does not say that it ended far from its minimum",
        "twinfit/fit.py: the search without bounds that follows a search with bounds that did not end is the fit when it ends inside the bounds at a chi square no higher than the first by the share ARITHMETIC, where it had to be strictly lower, so that two searches at one minimum that differ by units of the last place say that it has ended. That second search keeps the bounds as walls and never calls the model outside them",
        "twinfit/fit.py: every end is checked along each direction that the rank of the whitened derivatives left out, by moves of its parameters with chi square evaluated, and the search goes on from a lower point where one is found, so that a fit whose derivatives do not see such a direction does not say that it ended far from its minimum, `Fit.left_out_fall` and `Fit.left_out_flat` reporting the check",
        "twinfit/fit.py and plane.py: the step of a derivative stays inside the bounds of its parameter, its size read from the largest parameter only up to the width of the bounds, a central difference squeezed beside a bound and two points going inward at it, where the central difference stepped across the bound and a line of negative width gave no number",
        "twinfit/fit.py: where the two values of the model of a finite difference differ by less than `ROUNDED` times the rounding of their size, the step grows by factors of 100, at most `CLIMB` times and inside the bounds, and a larger step is kept only where its derivative agrees with that of the step before within `ULPS` roundings (`_slope`, `_rounded`). A derivative whose values differ by more is unchanged to the last bit. twinfit/plane.py: under a law of the variance `plane_fit` does not enlarge the step",
        "twinfit/fit.py: a fit refused at its start names its cause, the model giving no number a step away or the step wider than the place where the parameter acts, where each was said to hold nothing about a shared parameter. An own column that is not finite is refused at the start in the same words and later holds its parameter for a step, where numpy's solver stopped the fit",
        "twinfit/fit.py: a shared parameter that the own parameters of the records replace, or that can move with a parameter standing at a bound while the bounds allow it, has no bar, with its reason in `Fit.no_bar`, the own parameters named in `Fit.interchangeable` and the values between which chi square was evaluated unchanged in `Fit.unchanged_between`, where the bar was read with the own parameters taken out and the parameters at a bound held: three curves of width w + b_k with b_k >= 0 gave w = 0.99713 +- 0.00326 while w lower by 0.8 and every b_k higher by 0.8 gave the same curves, in 0.2.1 to 0.2.7",
        "twinfit/fit.py: the degrees of freedom of such a fit, `Fit.dof`, are the samples less the rank of the columns of the fitted parameters, where a shared parameter that the own parameters replace was counted as one parameter more, so the criterion by which the loop keeps a term counts it no longer. The linear picture, twinfit/linear.py, is not changed and still counts it where no own parameter stands at a bound: its `dof`, which `identify` and `propose` give, is then one under `Fit.dof`",
        "twinfit/fit.py: the search holds for a step a shared parameter whose column the own parameters reproduce to the rounding of the derivatives (`_replaced`), and a fit whose last step held a parameter that ends with a bar has not ended. From the first step at which no damped trial lowers chi square while a whole step still promises a fall, the own parameters follow the shared step in full in every trial (`_worth`, `_own_follow`), and a trial is then taken only where chi square falls",
        "twinfit/fit.py: each direction of the columns of the fitted parameters is cut at the rounding of the columns that take part in it, in `_interchangeable` and in the reading of the bars of the shared parameters alone (`_not_fixed` with `each`), and not at the rounding of the noisiest column, which leaves out a weak direction of two heights beside a slope that the slopes of the records replace",
        "twinfit/fit.py: where a direction left out holds more than `SHARE` of a shared parameter, its bar is read again from what the other fitted columns leave of its column, and withheld where that is under their rounding or gives another bar, the parameter named in `Fit.unresolved` and its reason in `Fit.no_bar`. The shared parameters that a trade does not need are not named as its partners",
        "twinfit/fit.py: the bar of each shared parameter that takes part in a direction that the records do not fix is read by moving along that direction, the other parameters fitted again twice at first order and chi square evaluated (`_bars_along`), and withheld where chi square stays within 1/4 of its minimum while the parameter moves farther than half its bar: in y = (a + b) x + eps b + c, with eps from 1e-10 to 1e-7, c has no bar, where the bar of c + eps b would stand up to 4.0e4 times too small",
        "twinfit/fit.py: where the normal matrix shows no direction that the records do not fix, the columns are read too, with those at their rounding left to `_interchangeable`, so that two shared slopes that add, (a1 + a2) x, are named. With each direction cut at the rounding of its own columns, a parameter with more than `PART`, a tenth, of a direction left out is named with it at once, and one with less only where the move along it takes the parameter farther than half its bar",
        "twinfit/fit.py and report.py: `Fit.sd_released` gives the bar of each shared parameter once more with every parameter at a bound free, read from the columns for a parameter that the others nearly replace and infinite where they replace it to their rounding, and the report gives both where the second is more than ten times the first. `Fit.correlated` and the report say when a record declares a correlated noise, which the bars do not read",
        "twinfit/fit.py, best.py, apart.py, report.py and loop.py: `Fit.aliased` names each pair along a direction that the records do not fix, with the sign of their correlation along it, so best.md, the groups of `apart` and the report still say that the two are not told apart, and the report and the loop's pages give the reason of a missing bar, where with no bar the pair had no correlation either and the report said that it was held at a bound",
        "twinfit/problem.py and twin.py: a record refuses an infinite standard deviation, where one that is not a number was refused already, and a correlation of its noise that is not a real number from 0 to under 1, and the draw of the noise refuses a coefficient outside that range, where 1.1 and a correlation that is not a number were taken and a negative one was drawn as white noise",
        "twinfit/twin.py and report.py: `admission` says of a shared parameter with no bar that is not at a bound that the records do not fix it apart from other parameters, shared or of each record, where it said that it was held at a bound, counts the sets on which a parameter has no bar away from any bound apart from those on which it is held at a bound, in `without_a_bar_off_a_bound_on`, and names each cause. The report says that a parameter has no bar in the fit of the records where it said that it was held at a bound, and says beside its bar that the records do not fix a parameter once the parameters at a bound are free",
        "twinfit/twin.py: `twin.noiseless` reports `returns_what_was_put_in` as False for shared parameters that the records do not tell apart, since their bars are not numbers, where it said True",
        "twinfit/loop.py: a refused term whose twin read too few sets is named as not fitted in the place of the term kept before it, in best.md and in the answer of the loop, where it was left out in silence",
        "twinfit/tutorial.py: the sentence of the tutorial on the scan of a second component is written from the rows of the scan, the fits that do not end and those that end with a bar above the size of the term, a size compatible with zero: the fit at the nearest distance ends. The sentences that the tutorial writes and those that it reads from the manual are in the terms of the statistical literature",
        "the pages of the package in the terms of the statistical literature and in the first person: the manual, the first page, the two tutorials, the page of the worked examples, the guide, the skill and the template for an agent, the page for a successor and the page of the recorded case. The twin is defined once on each page as a parametric bootstrap. The words that the reports print and the names of the API did not change",
        "twinfit/examples/gallery.py, gallery.json, EXAMPLES.md and the three projects that give their truth in words: the page of the worked examples in those terms, and the eleven examples run again on the code of 16 December 2026, before the last changes of the fit. The page held the lines computed on 9 November 2026, and on 13 November the report took the generalised grids of twinfit/where.py, which enter the largest excess that a line is taken from. On this code 30 of its 81 lines are larger than the page gave, by a factor of 1.36 at most. The example `returns`, run on older code too, has one line at 3.37 on the code of 9 November, as the page gave, and at 4.15 on the code of 0.2.0 and of 0.2.1, as on this code. No answer beyond the twin, no best model and no term of the page changes",
        "twinfit/README.md: the term file that the manual gives for the first model of `example clock` is given whole, its import, its term and its `why`, and the term names the shared parameter `centre`, where from 0.2.0 to 0.2.7 it read `center` and the term raised a ValueError. The manual states that the studies were not run again on the changes of the fit",
        "the first page, twinfit/PAGE.md, in the text of the repository's README, which opens on the experiment that the package came from, with one example of two widths that the records tell apart at three densities and not at one, an install line that names the version, what the standard deviations assume, the rule that keeps a term as the loop applies it, that the studies were not run again on the changes of the fit, a citation that names the repository, and four badges at its head, the tests, the release, the versions of Python and the license. Five of its lines leave out the names that the README gives to the contributions of that experiment",
        "tests/test_fit.py of the public repository: the cases of the standard deviations and of the degrees of freedom above, run by the continuous integration on every push",
        "the number 0.2.8, which the two tutorials print in their section 2",
    )},
    "0.2.9": {"digest": "4a1a42e6de2c79702fc090c85ba2ed0e236bbdbfd288ca811abdef9b77db61de", "changes": (
        "the code of 0.2.8: no .py file of the package changes but this one",
        "the first page, twinfit/PAGE.md, shorter: eight recorded curves and what the report finds in them, the method, one example of two widths, and three results on simulated data. The conditions under which the results hold stand on docs/LIMITS.md of the repository, and the numerical checks of the fit on its docs/NUMERICS.md",
        "the tutorial, the protocol of the agent and its skill name step 7 in plainer words, to ask a subagent to challenge the refinement: the step is the same",
        "the number 0.2.9, which the two tutorials print in their section 2",
    )},
    "0.2.10": {"digest": "05d869d649595f8eeb290172e25ed377be8a8a1263397f505d3e392daf2dac46", "changes": (
        "the code of 0.2.8: no .py file of the package changes but this one",
        "the first page, twinfit/PAGE.md: the critical value of the report on the recorded curves given as the 95th percentile of the largest statistic over the simulated data sets, the question of which parameters a design determines related to the learning of a Hamiltonian from a few local probes, with a design study of the repository, and shorter sentences",
        "CONTINUING.md no longer points to the pages of the bus test, which left the repository",
        "the number 0.2.10, which the two tutorials print in their section 2",
    )},
    "0.2.11": {"digest": "b9fe9ab6d0eea253750facdf772105cef0ad99fc6cce4f7af93d988569390f07", "changes": (
        "the fit of 0.2.8: of the package's .py files, only tutorial.py, plane.py and log.py change, in words that they write or print",
        "the first page, twinfit/PAGE.md: it opens on where a fitted model falls short, read from the data, and on the tests of the physical terms proposed to fix it, and it is shorter",
        "the manual's first sentence describes the package as the first page does",
        "CONTINUING.md points again to the pages of the bus test",
        "the tutorial's section on agents says that it needs a coding agent, and the table of plane.py and the figure of log.py no longer call an uncertainty honest",
        "the number 0.2.11, which the two tutorials print in their section 2",
    )},
    "0.2.12": {"digest": "b43f60f600a4340ca9cb6c73ef0a9af23a2c8f0c432e257e93c9ac0db3af3830", "changes": (
        "the fit: a shared parameter that a direction which the data do not fix moves, at first order or through the curvature of the model, has no standard deviation whatever the origin of the values, by moves along the direction measured in standard deviations (`fit._bars_along`)",
        "the first page, twinfit/PAGE.md: three expressions said more plainly",
        "the number 0.2.12, which the two tutorials print in their section 2",
    )},
}


def digest(root=None) -> str:
    """The digest of the package as it stands in a folder: each of its files by name and text, but this one."""
    home = Path(root) if root else Path(__file__).resolve().parent
    h = hashlib.sha256()
    for p in sorted(home.rglob("*")):
        name = p.relative_to(home).as_posix()
        if p.is_file() and "__pycache__" not in p.parts and p.suffix in (".py", ".md", ".json", ".toml", ".txt", ".csv") and name != "version.py":
            h.update(name.encode() + b"\0" + p.read_bytes() + b"\0")
    return h.hexdigest()


def check(root=None) -> str:
    """The number of the package, when its code is that of its number. Raises when a file was changed and the number
    was not: the change then needs a new number, its digest and what it changed, in `VERSIONS`."""
    found, held = digest(root), VERSIONS[__version__]["digest"]
    if found != held:
        raise ValueError(f"the code of the package is not that of its version {__version__}: its digest is {found} and the version holds {held}. "
                         "A change of the package is a new number in twinfit/version.py, with this digest and what it changed")
    return __version__


def stamp(root=None, last: str | None = None) -> str:
    """Writes the digest of the package as it stands into the entry of its current number, the one step that makes a
    version, and returns it. Refused where the current number is the one that was stamped last and the code moved since:
    a stamp never moves a version that was handed to a tester or committed, and a change asks a new number. `last`: the
    number that was stamped last. The step once lived outside the repository, where a reboot emptied it."""
    import re
    home = Path(root) if root else Path(__file__).resolve().parent
    found = digest(home)
    path = home / "version.py"
    text = path.read_text()
    entry = re.compile(r'("' + re.escape(__version__) + r'": \{"digest": ")([0-9A-Za-z]+)(")')
    held = entry.findall(text)
    if len(held) != 1:
        raise ValueError(f"version.py holds no single entry of {__version__} to stamp")
    if last == __version__ and held[0][1] not in (found, "PENDING"):
        raise ValueError(f"version {__version__} was stamped already with {held[0][1]}, and its code moved: give the change a new number")
    path.write_text(entry.sub(lambda m: m.group(1) + found + m.group(3), text))
    return found


if __name__ == "__main__":
    import sys
    if sys.argv[1:2] == ["--stamp"]:          # python -m twinfit.version --stamp [LAST]
        print(__version__, stamp(last=sys.argv[2] if len(sys.argv) > 2 else None))
    else:
        print(__version__, digest())
