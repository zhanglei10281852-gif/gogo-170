// Package dataset holds the analytical tables the tool ships with.
//
// A geochronology tool is awkward to try out: the interesting behaviour only
// shows on real runs, and real runs are files somebody else has. These tables
// are the ones worth being able to reach without a file: a clean isochron, one
// with an analysis that plainly does not belong, a step-heating run with a
// plateau, a run whose plateau reaches the end of the experiment, a table an
// instrument reported a zero uncertainty on, and a table for a decay system this
// tool has no constant for.
package dataset

import (
	"fmt"
	"sort"
	"strings"

	"isochron/internal/suite"
)

// Table is one shipped analytical table.
type Table struct {
	Name  string
	About string
	Text  string
}

var tables = map[string]Table{
	"amitsoq": {
		Name:  "amitsoq",
		About: "six whole-rock Rb-Sr analyses of an Archaean gneiss",
		Text: `# name: Amitsoq gneiss
# system: rb-sr
# about: six whole-rock analyses spanning a wide range of Rb/Sr
# label  x=87Rb/86Sr  sigma_x  y=87Sr/86Sr  sigma_y
AG-1  0.512  0.00026  0.726972  0.000040
AG-2  0.879  0.00044  0.745764  0.000040
AG-3  1.416  0.00071  0.773585  0.000040
AG-4  1.902  0.00095  0.798516  0.000040
AG-5  2.437  0.00122  0.826294  0.000040
AG-6  3.011  0.00151  0.855785  0.000040
`,
	},
	"chondrite": {
		Name:  "chondrite",
		About: "five Sm-Nd analyses of a chondrite suite",
		Text: `# name: Chondrite suite
# system: sm-nd
# about: five whole-rock Sm-Nd analyses over a narrow range of Sm/Nd
# label  x=147Sm/144Nd  sigma_x  y=143Nd/144Nd  sigma_y
CH-1  0.152  0.00020  0.5114309  0.000012
CH-2  0.187  0.00020  0.5124703  0.000012
CH-3  0.221  0.00025  0.5135154  0.000012
CH-4  0.268  0.00030  0.5149221  0.000012
CH-5  0.316  0.00035  0.5163900  0.000012
`,
	},
	"basalt": {
		Name:  "basalt",
		About: "six Rb-Sr analyses of a flood basalt, one of them plainly off the line",
		Text: `# name: Keweenawan flood basalt
# system: rb-sr
# about: six whole-rock analyses; one aliquot was contaminated during dissolution
# label  x=87Rb/86Sr  sigma_x  y=87Sr/86Sr  sigma_y
BS-1  0.210  0.00080  0.706492  0.000050
BS-2  0.550  0.00120  0.711678  0.000050
BS-3  0.980  0.00150  0.718418  0.000050
BS-4  1.440  0.00200  0.726103  0.000050
BS-5  1.970  0.00250  0.733671  0.000050
BS-6  2.530  0.00300  0.742414  0.000050
`,
	},
	"galena": {
		Name:  "galena",
		About: "five 238U/204Pb analyses of a lead ore suite",
		Text: `# name: Galena ore suite
# system: u-pb-238
# about: five analyses of galena and host rock, plotted against 204Pb
# label  x=238U/204Pb  sigma_x  y=206Pb/204Pb  sigma_y
ZR-1   9.40  0.020  14.2121  0.020
ZR-2  14.20  0.020  16.6791  0.020
ZR-3  21.70  0.030  20.6108  0.020
ZR-4  30.50  0.030  25.1587  0.020
ZR-5  41.30  0.040  30.8071  0.020
`,
	},
	"blankrun": {
		Name:  "blankrun",
		About: "an Rb-Sr table whose third aliquot came back with a zero uncertainty",
		Text: `# name: Kangamiut dyke, blank-affected run
# system: rb-sr
# about: the third aliquot lost the 86Sr baseline, so the instrument reported an uncertainty of zero
# label  x=87Rb/86Sr  sigma_x  y=87Sr/86Sr  sigma_y
KD-1  0.402  0.00040  0.712945  0.000045
KD-2  0.861  0.00060  0.725234  0.000045
KD-3  1.377  0.00090  0.739165  0.000000
KD-4  1.902  0.00120  0.753239  0.000045
KD-5  2.455  0.00160  0.768167  0.000045
`,
	},
	"lace": {
		Name:  "lace",
		About: "a 138La-138Ce table, a decay system this tool has no constant for",
		Text: `# name: Bushveld apatite
# system: la-ce
# about: 138La-138Ce analyses; the line can be fitted but no decay constant is tabulated
# label  x=138La/136Ce  sigma_x  y=138Ce/136Ce  sigma_y
LC-1  0.00210  0.00003  0.5123955  0.000012
LC-2  0.00480  0.00003  0.5125178  0.000012
LC-3  0.00790  0.00004  0.5126925  0.000012
LC-4  0.01120  0.00004  0.5128454  0.000012
LC-5  0.01510  0.00005  0.5130611  0.000012
`,
	},
	"stepheat": {
		Name:  "stepheat",
		About: "a twelve-step argon run with a plateau in the middle of the release",
		Text: `# name: Hercynian muscovite
# kind: stepheat
# about: twelve heating steps; low-temperature loss below and excess argon above
# label  39Ar%  age_Ma  sigma_Ma
550C    2.1  289.4  6.8
650C    3.4  302.1  4.9
720C    5.2  306.0  3.0
790C    9.8  316.2  2.4
850C   13.1  320.4  2.1
910C   15.6  317.1  1.9
970C   14.2  319.6  2.0
1030C  11.7  317.4  2.2
1090C   8.4  320.8  2.6
1150C   6.1  327.8  3.4
1250C   5.9  341.2  4.7
fuse    4.5  358.6  6.1
`,
	},
	"lateplateau": {
		Name:  "lateplateau",
		About: "a nine-step argon run whose plateau runs to the fusion step",
		Text: `# name: Caledonian hornblende
# kind: stepheat
# about: nine heating steps; the plateau begins at 950C and continues to the fusion step
# label  39Ar%  age_Ma  sigma_Ma
600C    3.2  412.6  7.1
700C    5.8  437.2  5.2
800C    8.1  455.9  4.0
880C   10.4  468.3  3.1
950C   15.7  478.2  2.2
1020C  18.3  481.9  2.0
1090C  16.9  479.1  2.1
1170C  12.4  482.3  2.5
fuse    9.2  477.9  3.0
`,
	},
	"disturbed": {
		Name:  "disturbed",
		About: "a seven-step argon run with no plateau at all",
		Text: `# name: Reheated biotite
# kind: stepheat
# about: seven heating steps that climb steadily; nothing agrees for long enough to be a plateau
# label  39Ar%  age_Ma  sigma_Ma
600C    8.4  102.6  2.1
700C   12.7  118.4  1.8
800C   16.2  134.9  1.6
880C   18.1  151.2  1.5
950C   17.4  168.8  1.6
1050C  15.0  186.1  1.9
fuse   12.2  204.7  2.4
`,
	},
}

// Names lists the shipped tables in name order.
func Names() []string {
	out := make([]string, 0, len(tables))
	for name := range tables {
		out = append(out, name)
	}
	sort.Strings(out)
	return out
}

// All lists the shipped tables in name order.
func All() []Table {
	out := make([]Table, 0, len(tables))
	for _, name := range Names() {
		out = append(out, tables[name])
	}
	return out
}

// Of looks a shipped table up by name.
func Of(name string) (Table, bool) {
	held, ok := tables[strings.ToLower(strings.TrimSpace(name))]
	return held, ok
}

// Load parses a shipped table.
func Load(name string) (*suite.Suite, error) {
	held, ok := Of(name)
	if !ok {
		return nil, fmt.Errorf("%q is not a shipped table; the shipped tables are %s",
			name, strings.Join(Names(), ", "))
	}
	return suite.ParseString(held.Name, held.Text)
}

// Render lists the shipped tables with what each one is for.
func Render() string {
	var b strings.Builder
	for _, held := range All() {
		fmt.Fprintf(&b, "%-12s %s\n", held.Name, held.About)
	}
	return b.String()
}
