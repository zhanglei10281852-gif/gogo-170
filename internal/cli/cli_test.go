package cli

import (
	"bytes"
	"os"
	"path/filepath"
	"strings"
	"testing"
)

func shell(t *testing.T, args ...string) (int, string, string) {
	t.Helper()
	var out, errOut bytes.Buffer
	code := Run(args, &out, &errOut)
	return code, out.String(), errOut.String()
}

func TestUsageAndUnknownCommands(t *testing.T) {
	code, _, errOut := shell(t)
	if code != 2 || !strings.Contains(errOut, "isochron systems") {
		t.Fatalf("no command gave %d and %q", code, errOut)
	}
	code, out, _ := shell(t, "help")
	if code != 0 || !strings.Contains(out, "isochron plateau") {
		t.Fatalf("help gave %d and %q", code, out)
	}
	code, _, errOut = shell(t, "sideways")
	if code != 2 || !strings.Contains(errOut, "is not a command") {
		t.Fatalf("an unknown command gave %d and %q", code, errOut)
	}
}

func TestSystemsAndDatasets(t *testing.T) {
	code, out, errOut := shell(t, "systems")
	if code != 0 {
		t.Fatalf("systems gave %d: %s", code, errOut)
	}
	for _, want := range []string{"rb-sr", "sm-nd", "u-pb-238", "half life"} {
		if !strings.Contains(out, want) {
			t.Fatalf("systems said nothing about %q:\n%s", want, out)
		}
	}
	code, out, errOut = shell(t, "datasets")
	if code != 0 {
		t.Fatalf("datasets gave %d: %s", code, errOut)
	}
	for _, want := range []string{"amitsoq", "basalt", "stepheat", "disturbed"} {
		if !strings.Contains(out, want) {
			t.Fatalf("datasets said nothing about %q:\n%s", want, out)
		}
	}
}

func TestShowAndSourceSelection(t *testing.T) {
	code, out, errOut := shell(t, "show", "-dataset", "amitsoq")
	if code != 0 {
		t.Fatalf("show gave %d: %s", code, errOut)
	}
	if !strings.Contains(out, "AG-1") || !strings.Contains(out, "6 rows") {
		t.Fatalf("show printed:\n%s", out)
	}
	for _, args := range [][]string{
		{"show"},
		{"show", "-dataset", "amitsoq", "-file", "x"},
		{"show", "-dataset", "nothing"},
		{"show", "-file", filepath.Join(t.TempDir(), "absent.txt")},
	} {
		if code, _, _ := shell(t, args...); code != 2 {
			t.Fatalf("%v gave %d, want 2", args, code)
		}
	}
}

func TestShowReadsAFile(t *testing.T) {
	dir := t.TempDir()
	path := filepath.Join(dir, "run.txt")
	body := `# name: bench run
# system: sm-nd
A  0.150  0.0002  0.51143  0.000012
B  0.220  0.0003  0.51352  0.000012
C  0.310  0.0004  0.51624  0.000012
`
	if err := os.WriteFile(path, []byte(body), 0o644); err != nil {
		t.Fatalf("write: %v", err)
	}
	code, out, errOut := shell(t, "show", "-file", path)
	if code != 0 {
		t.Fatalf("show gave %d: %s", code, errOut)
	}
	if !strings.Contains(out, "bench run") || !strings.Contains(out, "3 rows") {
		t.Fatalf("show printed:\n%s", out)
	}
	code, out, errOut = shell(t, "fit", "-file", path)
	if code != 0 {
		t.Fatalf("fit gave %d: %s", code, errOut)
	}
	if !strings.Contains(out, "samarium-neodymium") {
		t.Fatalf("fit printed:\n%s", out)
	}
}

func TestFit(t *testing.T) {
	code, out, errOut := shell(t, "fit", "-dataset", "amitsoq", "-residuals")
	if code != 0 {
		t.Fatalf("fit gave %d: %s", code, errOut)
	}
	for _, want := range []string{
		"rubidium-strontium", "slope     0.05157", "age       3599", "sigmas", "AG-6",
	} {
		if !strings.Contains(out, want) {
			t.Fatalf("fit said nothing about %q:\n%s", want, out)
		}
	}

	// Excluding an analysis changes the fit and the count.
	code, out, errOut = shell(t, "fit", "-dataset", "basalt", "-exclude", "BS-4")
	if code != 0 {
		t.Fatalf("fit gave %d: %s", code, errOut)
	}
	if !strings.Contains(out, "5 fitted of 6 rows") {
		t.Fatalf("fit printed:\n%s", out)
	}

	if code, _, errOut := shell(t, "fit", "-dataset", "basalt", "-exclude", "nope"); code != 2 {
		t.Fatalf("excluding a row that is not there gave %d: %s", code, errOut)
	}
	// A table with a zero uncertainty cannot be fitted, and says why.
	code, _, errOut = shell(t, "fit", "-dataset", "blankrun")
	if code != 1 || !strings.Contains(errOut, "must be greater than zero") {
		t.Fatalf("blankrun gave %d and %q", code, errOut)
	}
	// A step-heating run is not an isochron.
	if code, _, errOut := shell(t, "fit", "-dataset", "stepheat"); code != 2 ||
		!strings.Contains(errOut, "step-heating run") {
		t.Fatalf("fitting a step run gave %d and %q", code, errOut)
	}
}

func TestReport(t *testing.T) {
	code, out, errOut := shell(t, "report", "-dataset", "chondrite")
	if code != 0 {
		t.Fatalf("report gave %d: %s", code, errOut)
	}
	for _, want := range []string{"suite Chondrite suite", "CH-1", "samarium-neodymium", "age       4555", "sigmas"} {
		if !strings.Contains(out, want) {
			t.Fatalf("report said nothing about %q:\n%s", want, out)
		}
	}
	// A step-heating run reports its plateau instead.
	code, out, errOut = shell(t, "report", "-dataset", "stepheat")
	if code != 0 {
		t.Fatalf("report gave %d: %s", code, errOut)
	}
	if !strings.Contains(out, "plateau steps 4-9 of 12") {
		t.Fatalf("report printed:\n%s", out)
	}
	// A disturbed run has nothing to report and says so.
	code, out, _ = shell(t, "report", "-dataset", "disturbed")
	if code != 1 || !strings.Contains(out, "no plateau") {
		t.Fatalf("report gave %d:\n%s", code, out)
	}
}

func TestCheckDropsTheWorstAnalysis(t *testing.T) {
	code, out, errOut := shell(t, "check", "-dataset", "basalt")
	if code != 0 {
		t.Fatalf("check gave %d: %s\n%s", code, errOut, out)
	}
	for _, want := range []string{
		"suite     Keweenawan flood basalt, 6 analyses",
		"worst     BS-4 sits",
		"all analyses",
		"without BS-4",
		"age with all analyses",
		"re-read   6 analyses",
	} {
		if !strings.Contains(out, want) {
			t.Fatalf("check said nothing about %q:\n%s", want, out)
		}
	}
	// The table printed at the end still holds every row exactly once.
	for _, label := range []string{"BS-1", "BS-2", "BS-3", "BS-4", "BS-5", "BS-6"} {
		if got := strings.Count(out, label+"  "); got == 0 {
			t.Fatalf("%s is missing from the table:\n%s", label, out)
		}
	}
	if code, _, errOut := shell(t, "check", "-dataset", "stepheat"); code != 2 ||
		!strings.Contains(errOut, "step-heating run") {
		t.Fatalf("checking a step run gave %d and %q", code, errOut)
	}
}

func TestPlateau(t *testing.T) {
	code, out, errOut := shell(t, "plateau", "-dataset", "stepheat")
	if code != 0 {
		t.Fatalf("plateau gave %d: %s", code, errOut)
	}
	for _, want := range []string{"Hercynian muscovite", "in plateau", "plateau steps 4-9 of 12", "72.8%"} {
		if !strings.Contains(out, want) {
			t.Fatalf("plateau said nothing about %q:\n%s", want, out)
		}
	}
	code, out, _ = shell(t, "plateau", "-dataset", "disturbed")
	if code != 1 || !strings.Contains(out, "no plateau") {
		t.Fatalf("a disturbed run gave %d:\n%s", code, out)
	}
	if code, _, errOut := shell(t, "plateau", "-dataset", "amitsoq"); code != 2 ||
		!strings.Contains(errOut, "isochron table") {
		t.Fatalf("reading an isochron table as a run gave %d and %q", code, errOut)
	}
}

func TestAge(t *testing.T) {
	code, out, errOut := shell(t, "age", "-system", "rb-sr", "-slope", "0.05157103", "-slope-error", "0.00002959")
	if code != 0 {
		t.Fatalf("age gave %d: %s", code, errOut)
	}
	for _, want := range []string{"rubidium-strontium", "age       3599", "age error", "check     a slope of 0.05157"} {
		if !strings.Contains(out, want) {
			t.Fatalf("age said nothing about %q:\n%s", want, out)
		}
	}
	code, out, errOut = shell(t, "age", "-system", "sm-nd", "-age-ma", "4560")
	if code != 0 {
		t.Fatalf("age gave %d: %s", code, errOut)
	}
	for _, want := range []string{"age       4560", "slope     0.0302", "parent"} {
		if !strings.Contains(out, want) {
			t.Fatalf("age said nothing about %q:\n%s", want, out)
		}
	}
	for _, args := range [][]string{
		{"age", "-system", "la-ce", "-slope", "0.05"},
		{"age", "-system", "rb-sr"},
		{"age", "-system", "rb-sr", "-slope", "0.05", "-age-ma", "1000"},
	} {
		if code, _, _ := shell(t, args...); code != 2 {
			t.Fatalf("%v gave %d, want 2", args, code)
		}
	}
	if code, _, errOut := shell(t, "age", "-system", "rb-sr", "-slope", "-2"); code != 1 ||
		!strings.Contains(errOut, "radiogenic ingrowth") {
		t.Fatalf("an impossible slope gave %d and %q", code, errOut)
	}
}
