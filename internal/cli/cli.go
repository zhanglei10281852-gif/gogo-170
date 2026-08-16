// Package cli is the command line around the isochron tools.
//
// Everything a geochronologist wants from this tool is a table in and a few
// numbers out, so the interface is one subcommand per question: what does this
// suite fit to, what age does that slope mean, does this step-heating run have a
// plateau, and what happens to the answer if the suspect analysis is dropped.
package cli

import (
	"flag"
	"fmt"
	"io"
	"os"
	"strings"

	"isochron/internal/dataset"
	"isochron/internal/decay"
	"isochron/internal/plateau"
	"isochron/internal/report"
	"isochron/internal/suite"
	"isochron/internal/york"
)

const usage = `isochron reads analytical tables and works out ages from them.

  isochron systems                         list the tabulated decay systems
  isochron datasets                        list the tables the tool ships with
  isochron show    -dataset NAME | -file PATH
                                           print a table as it was read
  isochron fit     -dataset NAME | -file PATH [-exclude LABEL] [-residuals]
                                           fit a line and report the age
  isochron report  -dataset NAME | -file PATH
                                           the full report for a suite
  isochron check   -dataset NAME | -file PATH
                                           fit, drop the worst analysis, fit again
  isochron plateau -dataset NAME | -file PATH
                                           read an argon step-heating run
  isochron age     -system CODE (-slope M | -age-ma T)
                                           convert between a slope and an age
`

// Run carries out one command and returns the process exit code: 0 for a clean
// answer, 1 for a failure, 2 for a command line that could not be understood.
func Run(args []string, out, errOut io.Writer) int {
	if len(args) == 0 {
		fmt.Fprint(errOut, usage)
		return 2
	}
	switch args[0] {
	case "help", "-h", "--help":
		fmt.Fprint(out, usage)
		return 0
	case "systems":
		fmt.Fprint(out, decay.Render())
		return 0
	case "datasets":
		fmt.Fprint(out, dataset.Render())
		return 0
	case "show":
		return show(args[1:], out, errOut)
	case "fit":
		return fitCmd(args[1:], out, errOut)
	case "report":
		return reportCmd(args[1:], out, errOut)
	case "check":
		return check(args[1:], out, errOut)
	case "plateau":
		return plateauCmd(args[1:], out, errOut)
	case "age":
		return age(args[1:], out, errOut)
	default:
		fmt.Fprintf(errOut, "isochron: %q is not a command\n\n%s", args[0], usage)
		return 2
	}
}

// source adds the two ways of naming a table to a flag set.
type source struct {
	dataset *string
	file    *string
}

func addSource(set *flag.FlagSet) source {
	return source{
		dataset: set.String("dataset", "", "name of a table the tool ships with"),
		file:    set.String("file", "", "path to an analytical table"),
	}
}

func (s source) load(errOut io.Writer) (*suite.Suite, bool) {
	if (*s.dataset == "") == (*s.file == "") {
		fmt.Fprintf(errOut, "isochron: name exactly one of -dataset or -file\n")
		return nil, false
	}
	if *s.dataset != "" {
		held, err := dataset.Load(*s.dataset)
		if err != nil {
			fmt.Fprintf(errOut, "isochron: %v\n", err)
			return nil, false
		}
		return held, true
	}
	handle, err := os.Open(*s.file)
	if err != nil {
		fmt.Fprintf(errOut, "isochron: %v\n", err)
		return nil, false
	}
	defer handle.Close()
	held, err := suite.Parse(*s.file, handle)
	if err != nil {
		fmt.Fprintf(errOut, "isochron: %v\n", err)
		return nil, false
	}
	return held, true
}

func show(args []string, out, errOut io.Writer) int {
	set := flag.NewFlagSet("show", flag.ContinueOnError)
	set.SetOutput(errOut)
	src := addSource(set)
	if err := set.Parse(args); err != nil {
		return 2
	}
	held, ok := src.load(errOut)
	if !ok {
		return 2
	}
	fmt.Fprint(out, held.Table())
	return 0
}

func fitCmd(args []string, out, errOut io.Writer) int {
	set := flag.NewFlagSet("fit", flag.ContinueOnError)
	set.SetOutput(errOut)
	src := addSource(set)
	exclude := set.String("exclude", "", "label of an analysis to leave out of the fit")
	residuals := set.Bool("residuals", false, "also print each analysis against the line")
	if err := set.Parse(args); err != nil {
		return 2
	}
	held, ok := src.load(errOut)
	if !ok {
		return 2
	}
	if held.Kind == suite.StepHeat {
		fmt.Fprintf(errOut, "isochron: %s is a step-heating run; use the plateau command\n", held.Name)
		return 2
	}
	if *exclude != "" {
		if err := held.Exclude(*exclude); err != nil {
			fmt.Fprintf(errOut, "isochron: %v\n", err)
			return 2
		}
	}
	points := held.Fitted()
	fit, err := york.Line(points)
	if err != nil {
		fmt.Fprintf(errOut, "isochron: %v\n", err)
		return 1
	}
	fmt.Fprint(out, report.Isochron(held, fit))
	if *residuals {
		fmt.Fprint(out, report.Residuals(points, fit))
	}
	return 0
}

func reportCmd(args []string, out, errOut io.Writer) int {
	set := flag.NewFlagSet("report", flag.ContinueOnError)
	set.SetOutput(errOut)
	src := addSource(set)
	if err := set.Parse(args); err != nil {
		return 2
	}
	held, ok := src.load(errOut)
	if !ok {
		return 2
	}
	if held.Kind == suite.StepHeat {
		steps := held.Steps()
		result, found, err := plateau.Find(steps)
		if err != nil {
			fmt.Fprintf(errOut, "isochron: %v\n", err)
			return 1
		}
		fmt.Fprint(out, report.Plateau(held, steps, result, found))
		if !found {
			return 1
		}
		return 0
	}
	points := held.Fitted()
	fit, err := york.Line(points)
	if err != nil {
		fmt.Fprintf(errOut, "isochron: %v\n", err)
		return 1
	}
	fmt.Fprint(out, held.Table())
	fmt.Fprint(out, report.Isochron(held, fit))
	fmt.Fprint(out, report.Residuals(points, fit))
	return 0
}

// check fits the whole suite, names the analysis that sits furthest from the
// line, fits again without it, and then re-reads the suite so the two fits can
// be compared against the table they came from.
func check(args []string, out, errOut io.Writer) int {
	set := flag.NewFlagSet("check", flag.ContinueOnError)
	set.SetOutput(errOut)
	src := addSource(set)
	if err := set.Parse(args); err != nil {
		return 2
	}
	held, ok := src.load(errOut)
	if !ok {
		return 2
	}
	if held.Kind == suite.StepHeat {
		fmt.Fprintf(errOut, "isochron: %s is a step-heating run; use the plateau command\n", held.Name)
		return 2
	}

	all := held.Fitted()
	before, err := york.Line(all)
	if err != nil {
		fmt.Fprintf(errOut, "isochron: %v\n", err)
		return 1
	}
	worst, sigmas := before.Worst(all)
	if worst < 0 {
		fmt.Fprintf(errOut, "isochron: the fit produced no residuals to look at\n")
		return 1
	}
	dropped := all[worst].Label
	fmt.Fprintf(out, "suite     %s, %d analyses\n", held.Name, held.Count())
	fmt.Fprintf(out, "worst     %s sits %.2f sigma from the line\n", dropped, sigmas)

	// Drop the suspect analysis from the caller's own list of rows. Filtering in
	// place is the usual way to do this; it must not reach the suite, because the
	// suite is re-read below and by every later command.
	rows := held.Analyses()
	kept := rows[:0]
	for _, row := range rows {
		if row.Label == dropped {
			continue
		}
		kept = append(kept, row)
	}
	trimmed := make([]york.Point, 0, len(kept))
	for _, row := range kept {
		trimmed = append(trimmed, row.Point())
	}
	after, err := york.Line(trimmed)
	if err != nil {
		fmt.Fprintf(errOut, "isochron: %v\n", err)
		return 1
	}
	fmt.Fprint(out, report.Compare(held, before, after, dropped))

	again, err := york.Line(held.Fitted())
	if err != nil {
		fmt.Fprintf(errOut, "isochron: %v\n", err)
		return 1
	}
	fmt.Fprintf(out, "re-read   %d analyses, slope %.8g, mswd %.4g\n", again.N, again.Slope, again.MSWD)
	fmt.Fprint(out, held.Table())
	if again.N != before.N || again.Slope != before.Slope {
		fmt.Fprintf(errOut, "isochron: the suite no longer fits the way it did before the analysis was dropped\n")
		return 1
	}
	return 0
}

func plateauCmd(args []string, out, errOut io.Writer) int {
	set := flag.NewFlagSet("plateau", flag.ContinueOnError)
	set.SetOutput(errOut)
	src := addSource(set)
	if err := set.Parse(args); err != nil {
		return 2
	}
	held, ok := src.load(errOut)
	if !ok {
		return 2
	}
	if held.Kind != suite.StepHeat {
		fmt.Fprintf(errOut, "isochron: %s is an isochron table; use the fit command\n", held.Name)
		return 2
	}
	steps := held.Steps()
	result, found, err := plateau.Find(steps)
	if err != nil {
		fmt.Fprintf(errOut, "isochron: %v\n", err)
		return 1
	}
	fmt.Fprint(out, report.Plateau(held, steps, result, found))
	if !found {
		return 1
	}
	return 0
}

func age(args []string, out, errOut io.Writer) int {
	set := flag.NewFlagSet("age", flag.ContinueOnError)
	set.SetOutput(errOut)
	code := set.String("system", "rb-sr", "decay system code")
	slope := set.Float64("slope", 0, "isochron slope to convert to an age")
	slopeErr := set.Float64("slope-error", 0, "one-sigma uncertainty on the slope")
	ageMa := set.Float64("age-ma", 0, "age in Ma to convert to a slope")
	if err := set.Parse(args); err != nil {
		return 2
	}
	system := decay.Of(*code)
	if system == nil {
		fmt.Fprintf(errOut, "isochron: no decay constant is tabulated for %q; the tabulated codes are %s\n",
			*code, strings.Join(decay.Codes(), ", "))
		return 2
	}
	if (*slope == 0) == (*ageMa == 0) {
		fmt.Fprintf(errOut, "isochron: name exactly one of -slope or -age-ma\n")
		return 2
	}
	fmt.Fprintf(out, "system    %s\n", system)
	if *ageMa != 0 {
		years := *ageMa * 1e6
		fmt.Fprintf(out, "age       %.6g Ma\n", *ageMa)
		fmt.Fprintf(out, "slope     %.10g\n", system.SlopeFromAge(years))
		fmt.Fprintf(out, "parent    %.6g of it is left\n", system.Elapsed(years))
		return 0
	}
	years, err := system.AgeFromSlope(*slope)
	if err != nil {
		fmt.Fprintf(errOut, "isochron: %v\n", err)
		return 1
	}
	fmt.Fprintf(out, "slope     %.10g\n", *slope)
	fmt.Fprintf(out, "age       %.6g Ma\n", decay.Ma(years))
	if *slopeErr != 0 {
		fmt.Fprintf(out, "age error %.4g Ma (analytical), %.4g Ma including lambda\n",
			decay.Ma(system.AgeError(*slope, *slopeErr)),
			decay.Ma(system.AgeErrorWithLambda(*slope, *slopeErr)))
	}
	fmt.Fprintf(out, "check     a slope of %.10g comes back from that age\n", system.SlopeFromAge(years))
	return 0
}
