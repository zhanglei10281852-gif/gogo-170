package suite

import (
	"strings"
	"testing"
)

const isochronTable = `# name: Amitsoq gneiss
# system: rb-sr
# about: six whole-rock analyses
# label  x  sigma_x  y  sigma_y
AG-1  0.512  0.00026  0.726972  0.000040
AG-2  0.879  0.00044  0.745764  0.000040
AG-3  1.416  0.00071  0.773585  0.000040  0.35
`

const stepTable = `# name: Hercynian muscovite
# kind: stepheat
# about: three heating steps
# label  39Ar%  age_Ma  sigma_Ma
550C   20.0  289.4  6.8
650C   30.0  302.1  4.9
720C   50.0  306.0  3.0
`

func TestParseAnIsochronTable(t *testing.T) {
	held, err := ParseString("table", isochronTable)
	if err != nil {
		t.Fatalf("Parse: %v", err)
	}
	if held.Name != "Amitsoq gneiss" || held.System != "rb-sr" || held.Kind != Isochron {
		t.Fatalf("header read as %+v", held)
	}
	if held.About != "six whole-rock analyses" {
		t.Fatalf("about=%q", held.About)
	}
	if held.Count() != 3 {
		t.Fatalf("count=%d, want 3", held.Count())
	}
	rows := held.Analyses()
	if rows[0].Label != "AG-1" || rows[0].X != 0.512 || rows[0].SigmaX != 0.00026 {
		t.Fatalf("first row is %+v", rows[0])
	}
	if rows[0].Y != 0.726972 || rows[0].SigmaY != 0.000040 || rows[0].Corr != 0 {
		t.Fatalf("first row is %+v", rows[0])
	}
	// The line numbers point at the file, not at the row index.
	if rows[0].Line != 5 || rows[2].Line != 7 {
		t.Fatalf("line numbers are %d and %d, want 5 and 7", rows[0].Line, rows[2].Line)
	}
	// The optional sixth field is the correlation coefficient.
	if rows[2].Corr != 0.35 {
		t.Fatalf("r=%g, want 0.35", rows[2].Corr)
	}
	if got := strings.Join(held.Labels(), ","); got != "AG-1,AG-2,AG-3" {
		t.Fatalf("labels=%q", got)
	}
}

func TestParseAStepHeatingTable(t *testing.T) {
	held, err := ParseString("table", stepTable)
	if err != nil {
		t.Fatalf("Parse: %v", err)
	}
	if held.Kind != StepHeat || held.Count() != 3 {
		t.Fatalf("read as %+v with %d rows", held.Kind, held.Count())
	}
	steps := held.Steps()
	if steps[0].Label != "550C" {
		t.Fatalf("first step is %+v", steps[0])
	}
	// The share is written as a percentage and held as a fraction.
	if steps[0].Fraction != 0.20 {
		t.Fatalf("fraction=%g, want 0.20", steps[0].Fraction)
	}
	// Ages are written in Ma and held in years.
	if steps[0].Age.Val != 289.4e6 || steps[0].Age.Sigma != 6.8e6 {
		t.Fatalf("age=%+v", steps[0].Age)
	}
	if got := held.Table(); !strings.Contains(got, "289.4") || !strings.Contains(got, "stepheat") {
		t.Fatalf("printed:\n%s", got)
	}
}

func TestAnalysesAndStepsAreTheCallersCopy(t *testing.T) {
	held, err := ParseString("table", isochronTable)
	if err != nil {
		t.Fatalf("Parse: %v", err)
	}
	rows := held.Analyses()
	rows[0].Label = "CHANGED"
	rows[0].X = 99
	if again := held.Analyses(); again[0].Label != "AG-1" || again[0].X != 0.512 {
		t.Fatalf("writing into the rows changed the suite: %+v", again[0])
	}
	one, two := held.Analyses(), held.Analyses()
	one[1].Y = 0
	if two[1].Y == 0 {
		t.Fatalf("two readers share one slice")
	}

	run, err := ParseString("table", stepTable)
	if err != nil {
		t.Fatalf("Parse: %v", err)
	}
	steps := run.Steps()
	steps[0].Label = "CHANGED"
	if run.Steps()[0].Label != "550C" {
		t.Fatalf("writing into the steps changed the run")
	}
}

func TestSortedIsByIncreasingX(t *testing.T) {
	held, err := ParseString("table", `# system: rb-sr
C  3.0  0.01  0.9  0.001
A  1.0  0.01  0.7  0.001
B  2.0  0.01  0.8  0.001
`)
	if err != nil {
		t.Fatalf("Parse: %v", err)
	}
	sorted := held.Sorted()
	if sorted[0].Label != "A" || sorted[1].Label != "B" || sorted[2].Label != "C" {
		t.Fatalf("sorted order is %s, %s, %s", sorted[0].Label, sorted[1].Label, sorted[2].Label)
	}
	// Sorting the copy leaves the table in the order it was read.
	if got := strings.Join(held.Labels(), ","); got != "C,A,B" {
		t.Fatalf("the table order is now %q", got)
	}
}

func TestExcludeAndInclude(t *testing.T) {
	held, err := ParseString("table", isochronTable)
	if err != nil {
		t.Fatalf("Parse: %v", err)
	}
	if got := len(held.Fitted()); got != 3 {
		t.Fatalf("%d rows are fitted, want 3", got)
	}
	if err := held.Exclude("AG-2"); err != nil {
		t.Fatalf("Exclude: %v", err)
	}
	fitted := held.Fitted()
	if len(fitted) != 2 || fitted[0].Label != "AG-1" || fitted[1].Label != "AG-3" {
		t.Fatalf("fitted rows are %+v", fitted)
	}
	if !strings.Contains(held.Table(), "excluded") {
		t.Fatalf("the table should show the excluded row:\n%s", held.Table())
	}
	if err := held.Include("AG-2"); err != nil {
		t.Fatalf("Include: %v", err)
	}
	if got := len(held.Fitted()); got != 3 {
		t.Fatalf("%d rows are fitted after including it again", got)
	}
	if err := held.Exclude("nope"); err == nil {
		t.Fatalf("excluding a row that is not there should be refused")
	}
	if err := held.Include("nope"); err == nil {
		t.Fatalf("including a row that is not there should be refused")
	}
}

func TestPointCarriesEverythingTheFitterNeeds(t *testing.T) {
	held, _ := ParseString("table", isochronTable)
	row := held.Analyses()[2]
	p := row.Point()
	if p.Label != row.Label || p.X != row.X || p.SigmaX != row.SigmaX ||
		p.Y != row.Y || p.SigmaY != row.SigmaY || p.Corr != row.Corr {
		t.Fatalf("point %+v does not match row %+v", p, row)
	}
}

func TestTablesThatAreRefused(t *testing.T) {
	for _, bad := range []struct {
		about string
		text  string
		says  string
	}{
		{"no rows", "# name: empty\n# system: rb-sr\n", "holds no analyses"},
		{"too few fields", "# system: rb-sr\nAG-1  0.5  0.01  0.7\n", "needs 5 or 6 fields"},
		{"too many fields", "# system: rb-sr\nAG-1  0.5  0.01  0.7  0.001  0.3  9\n", "needs 5 or 6 fields"},
		{"x not a number", "# system: rb-sr\nAG-1  wide  0.01  0.7  0.001\n", "x is"},
		{"sigma_y not a number", "# system: rb-sr\nAG-1  0.5  0.01  0.7  tight\n", "sigma_y is"},
		{"r not a number", "# system: rb-sr\nAG-1  0.5  0.01  0.7  0.001  loose\n", "r is"},
		{"repeated label", "# system: rb-sr\nAG-1  0.5  0.01  0.7  0.001\nAG-1  0.6  0.01  0.8  0.001\n", "already appears on line"},
		{"unknown kind", "# kind: sideways\nAG-1  0.5  0.01  0.7  0.001\n", "is neither"},
		{"step row too short", "# kind: stepheat\n550C  20.0  289.4\n", "needs 4 fields"},
		{"step share not a number", "# kind: stepheat\n550C  most  289.4  6.8\n", "39Ar share is"},
		{"step age not a number", "# kind: stepheat\n550C  20.0  old  6.8\n", "the age is"},
		{"step sigma not a number", "# kind: stepheat\n550C  20.0  289.4  vague\n", "uncertainty is"},
	} {
		_, err := ParseString("table", bad.text)
		if err == nil {
			t.Fatalf("%s should be refused", bad.about)
		}
		if !strings.Contains(err.Error(), bad.says) {
			t.Fatalf("%s gave %q, want it to mention %q", bad.about, err, bad.says)
		}
	}
}

func TestTheNumbersAreReadAsWritten(t *testing.T) {
	// A zero or negative uncertainty is read without complaint: whether the
	// numbers can be fitted is decided by the fitter, which is the only place
	// that knows what a weight of infinity would do.
	held, err := ParseString("table", `# system: rb-sr
KD-1  0.402  0.0004  0.712945  0.000045
KD-2  0.861  0.0006  0.725234  0.000000
KD-3  1.377  0.0009  0.739165  -0.00001
`)
	if err != nil {
		t.Fatalf("Parse: %v", err)
	}
	rows := held.Analyses()
	if rows[1].SigmaY != 0 || rows[2].SigmaY != -0.00001 {
		t.Fatalf("uncertainties read as %g and %g", rows[1].SigmaY, rows[2].SigmaY)
	}
	if held.Count() != 3 {
		t.Fatalf("count=%d", held.Count())
	}
}

func TestBlankLinesAndPlainCommentsAreIgnored(t *testing.T) {
	held, err := ParseString("table", `
# name: spaced out

# a plain comment with no colon at all

AG-1  0.5  0.01  0.7  0.001

AG-2  1.5  0.01  0.8  0.001

AG-3  2.5  0.01  0.9  0.001
`)
	if err != nil {
		t.Fatalf("Parse: %v", err)
	}
	if held.Count() != 3 || held.Name != "spaced out" {
		t.Fatalf("read %d rows of %q", held.Count(), held.Name)
	}
	// A table with no name of its own is named after where it came from.
	anonymous, err := ParseString("run-sheet.txt", "AG-1  0.5  0.01  0.7  0.001\nAG-2  1.5  0.01  0.8  0.001\nAG-3  2.5  0.01  0.9  0.001\n")
	if err != nil {
		t.Fatalf("Parse: %v", err)
	}
	if anonymous.Name != "run-sheet.txt" {
		t.Fatalf("name=%q", anonymous.Name)
	}
	if anonymous.System != "" {
		t.Fatalf("system=%q, want none named", anonymous.System)
	}
}
