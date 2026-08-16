// Package suite reads the analytical table a laboratory hands over and holds it
// as a suite of analyses.
//
// The tables are plain text because that is what comes out of a mass
// spectrometer run sheet: a few header lines naming the sample and the decay
// system, then one line per analysis. Every complaint about a table names the
// line it came from, because the person fixing it is looking at that file.
//
// The numbers are read as they are written. Whether a set of numbers can be
// fitted or dated is decided further on: a laboratory may well hold data for a
// decay system this tool has no constant for, and such a table is still worth
// reading.
package suite

import (
	"bufio"
	"fmt"
	"io"
	"sort"
	"strconv"
	"strings"

	"isochron/internal/plateau"
	"isochron/internal/quant"
	"isochron/internal/york"
)

// Kind is what an analytical table holds.
type Kind string

const (
	// Isochron is a table of paired isotope ratios to fit a line through.
	Isochron Kind = "isochron"
	// StepHeat is an argon step-heating run.
	StepHeat Kind = "stepheat"
)

// Analysis is one row of an isochron table.
type Analysis struct {
	Line     int
	Label    string
	X        float64
	SigmaX   float64
	Y        float64
	SigmaY   float64
	Corr     float64
	Excluded bool
}

// Suite is one analytical table.
type Suite struct {
	Source string
	Name   string
	System string
	About  string
	Kind   Kind

	analyses  []Analysis
	steps     []plateau.Step
	stepLines []int
}

// Count is how many rows the table holds.
func (s *Suite) Count() int {
	if s.Kind == StepHeat {
		return len(s.steps)
	}
	return len(s.analyses)
}

// Analyses lists the rows of an isochron table. The caller is handed its own
// copy, so filtering or reordering what it gets back cannot reach the suite.
func (s *Suite) Analyses() []Analysis {
	out := make([]Analysis, len(s.analyses))
	copy(out, s.analyses)
	return out
}

// Steps lists the steps of a step-heating run, as the caller's own copy.
func (s *Suite) Steps() []plateau.Step {
	out := make([]plateau.Step, len(s.steps))
	copy(out, s.steps)
	return out
}

// Fitted turns the rows that have not been excluded into points for the fitter.
func (s *Suite) Fitted() []york.Point {
	out := make([]york.Point, 0, len(s.analyses))
	for _, a := range s.analyses {
		if a.Excluded {
			continue
		}
		out = append(out, a.Point())
	}
	return out
}

// Point turns one row into a point for the fitter.
func (a Analysis) Point() york.Point {
	return york.Point{
		Label: a.Label, X: a.X, SigmaX: a.SigmaX,
		Y: a.Y, SigmaY: a.SigmaY, Corr: a.Corr,
	}
}

// Exclude marks a row as not to be fitted.
func (s *Suite) Exclude(label string) error {
	for i := range s.analyses {
		if s.analyses[i].Label == label {
			s.analyses[i].Excluded = true
			return nil
		}
	}
	return fmt.Errorf("no analysis labelled %s in %s", label, s.Name)
}

// Include puts an excluded row back.
func (s *Suite) Include(label string) error {
	for i := range s.analyses {
		if s.analyses[i].Label == label {
			s.analyses[i].Excluded = false
			return nil
		}
	}
	return fmt.Errorf("no analysis labelled %s in %s", label, s.Name)
}

// Labels lists the row labels in table order.
func (s *Suite) Labels() []string {
	out := make([]string, 0, len(s.analyses))
	for _, a := range s.analyses {
		out = append(out, a.Label)
	}
	return out
}

// Sorted lists the rows in order of increasing x, which is how an isochron is
// read off a plot. It is the caller's own copy.
func (s *Suite) Sorted() []Analysis {
	out := s.Analyses()
	sort.SliceStable(out, func(i, j int) bool { return out[i].X < out[j].X })
	return out
}

// Table prints the suite the way the run sheet does.
func (s *Suite) Table() string {
	var b strings.Builder
	fmt.Fprintf(&b, "suite %s", s.Name)
	if s.System != "" {
		fmt.Fprintf(&b, " (%s)", s.System)
	}
	fmt.Fprintf(&b, ", %d rows, kind %s\n", s.Count(), s.Kind)
	if s.About != "" {
		fmt.Fprintf(&b, "%s\n", s.About)
	}
	if s.Kind == StepHeat {
		fmt.Fprintf(&b, "%-5s %-10s %10s %14s\n", "line", "label", "39Ar %", "age Ma")
		for i, step := range s.steps {
			fmt.Fprintf(&b, "%-5d %-10s %10.2f %14s\n",
				s.stepLines[i], step.Label, 100*step.Fraction, step.Age.Scale(1e-6).String())
		}
		return b.String()
	}
	fmt.Fprintf(&b, "%-5s %-10s %12s %10s %12s %10s %8s %s\n",
		"line", "label", "x", "sigma_x", "y", "sigma_y", "r", "state")
	for _, a := range s.analyses {
		state := "fitted"
		if a.Excluded {
			state = "excluded"
		}
		fmt.Fprintf(&b, "%-5d %-10s %12.6g %10.4g %12.8g %10.4g %8.3f %s\n",
			a.Line, a.Label, a.X, a.SigmaX, a.Y, a.SigmaY, a.Corr, state)
	}
	return b.String()
}

// Parse reads an analytical table. Header lines start with a hash and carry
// key-value pairs; everything else is a row.
func Parse(source string, r io.Reader) (*Suite, error) {
	out := &Suite{Source: source, Kind: Isochron}
	scanner := bufio.NewScanner(r)
	scanner.Buffer(make([]byte, 0, 64*1024), 1024*1024)
	line := 0
	for scanner.Scan() {
		line++
		text := strings.TrimSpace(scanner.Text())
		if text == "" {
			continue
		}
		if strings.HasPrefix(text, "#") {
			if err := out.header(line, strings.TrimSpace(strings.TrimPrefix(text, "#"))); err != nil {
				return nil, err
			}
			continue
		}
		if err := out.row(line, text); err != nil {
			return nil, err
		}
	}
	if err := scanner.Err(); err != nil {
		return nil, fmt.Errorf("%s: %v", source, err)
	}
	if out.Name == "" {
		out.Name = source
	}
	if out.Count() == 0 {
		return nil, fmt.Errorf("%s: the table holds no analyses", source)
	}
	return out, nil
}

// ParseString reads a table held in a string.
func ParseString(source, text string) (*Suite, error) {
	return Parse(source, strings.NewReader(text))
}

func (s *Suite) header(line int, text string) error {
	cut := strings.Index(text, ":")
	if cut < 0 {
		// A comment that is not a key-value pair is just a comment, which is how
		// column headings are written.
		return nil
	}
	key := strings.ToLower(strings.TrimSpace(text[:cut]))
	value := strings.TrimSpace(text[cut+1:])
	switch key {
	case "name":
		s.Name = value
	case "system":
		s.System = strings.ToLower(value)
	case "about":
		s.About = value
	case "kind":
		switch Kind(strings.ToLower(value)) {
		case Isochron:
			s.Kind = Isochron
		case StepHeat:
			s.Kind = StepHeat
		default:
			return fmt.Errorf("%s line %d: %q is neither %s nor %s", s.Source, line, value, Isochron, StepHeat)
		}
	}
	return nil
}

func (s *Suite) row(line int, text string) error {
	fields := strings.Fields(text)
	if s.Kind == StepHeat {
		return s.stepRow(line, fields)
	}
	if len(fields) != 5 && len(fields) != 6 {
		return fmt.Errorf("%s line %d: an isochron row needs 5 or 6 fields (label x sigma_x y sigma_y [r]), got %d",
			s.Source, line, len(fields))
	}
	a := Analysis{Line: line, Label: fields[0]}
	numbers := []struct {
		name string
		into *float64
	}{
		{"x", &a.X}, {"sigma_x", &a.SigmaX}, {"y", &a.Y}, {"sigma_y", &a.SigmaY},
	}
	for i, want := range numbers {
		v, err := strconv.ParseFloat(fields[i+1], 64)
		if err != nil {
			return fmt.Errorf("%s line %d: %s is %q, which is not a number", s.Source, line, want.name, fields[i+1])
		}
		*want.into = v
	}
	if len(fields) == 6 {
		v, err := strconv.ParseFloat(fields[5], 64)
		if err != nil {
			return fmt.Errorf("%s line %d: r is %q, which is not a number", s.Source, line, fields[5])
		}
		a.Corr = v
	}
	for _, held := range s.analyses {
		if held.Label == a.Label {
			return fmt.Errorf("%s line %d: label %s already appears on line %d", s.Source, line, a.Label, held.Line)
		}
	}
	s.analyses = append(s.analyses, a)
	return nil
}

func (s *Suite) stepRow(line int, fields []string) error {
	if len(fields) != 4 {
		return fmt.Errorf("%s line %d: a step-heating row needs 4 fields (label 39Ar%% age_Ma sigma_Ma), got %d",
			s.Source, line, len(fields))
	}
	pct, err := strconv.ParseFloat(fields[1], 64)
	if err != nil {
		return fmt.Errorf("%s line %d: the 39Ar share is %q, which is not a number", s.Source, line, fields[1])
	}
	age, err := strconv.ParseFloat(fields[2], 64)
	if err != nil {
		return fmt.Errorf("%s line %d: the age is %q, which is not a number", s.Source, line, fields[2])
	}
	sigma, err := strconv.ParseFloat(fields[3], 64)
	if err != nil {
		return fmt.Errorf("%s line %d: the uncertainty is %q, which is not a number", s.Source, line, fields[3])
	}
	s.steps = append(s.steps, plateau.Step{
		Label:    fields[0],
		Fraction: pct / 100,
		Age:      quant.New(age*1e6, sigma*1e6),
	})
	s.stepLines = append(s.stepLines, line)
	return nil
}
