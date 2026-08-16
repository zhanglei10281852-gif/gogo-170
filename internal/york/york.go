// Package york fits a straight line to points that carry uncertainty in both
// coordinates.
//
// An isochron is a line through analyses whose x and y are both isotope ratios,
// both measured, both uncertain, and often correlated with each other because
// they share a denominator. Ordinary least squares assumes the x values are
// exact and is therefore the wrong tool: it biases the slope, and the slope is
// the age. The fit used here is the iterative least-squares solution for
// correlated errors in both coordinates, which reduces to weighted least
// squares on y when the x uncertainties go to zero.
package york

import (
	"errors"
	"fmt"
	"math"
	"strings"
)

// Sentinel errors. Callers match with errors.Is so that the wrapped messages,
// which name the offending point, do not break error handling.
var (
	// ErrTooFewPoints is a fit asked for on fewer than three analyses.
	ErrTooFewPoints = errors.New("a line needs at least three analyses")
	// ErrNonPositiveSigma is an analysis whose uncertainty is zero or negative.
	ErrNonPositiveSigma = errors.New("an uncertainty must be greater than zero")
	// ErrBadCorrelation is a correlation coefficient outside the open interval
	// from minus one to one.
	ErrBadCorrelation = errors.New("a correlation coefficient must lie between -1 and 1")
	// ErrNoConvergence is an iteration that did not settle.
	ErrNoConvergence = errors.New("the fit did not converge")
	// ErrDegenerate is a set of analyses that carries no slope information,
	// for example because every x is the same.
	ErrDegenerate = errors.New("the analyses do not constrain a slope")
)

// MaxIterations bounds the refinement loop. The fit normally settles in well
// under ten passes; the bound is there so a pathological data set fails loudly
// instead of spinning.
const MaxIterations = 200

// Tolerance is the relative change in the slope at which the iteration stops.
const Tolerance = 1e-14

// Point is one analysis: two measured ratios, their one-sigma uncertainties and
// the correlation between them.
type Point struct {
	Label  string
	X      float64
	SigmaX float64
	Y      float64
	SigmaY float64
	Corr   float64
}

// Fit is the fitted line.
type Fit struct {
	N            int
	Slope        float64
	SlopeErr     float64
	Intercept    float64
	InterceptErr float64
	MSWD         float64
	Iterations   int
	Residuals    []float64
	CentroidX    float64
	CentroidY    float64
}

// Predict is the y the line gives for an x.
func (f Fit) Predict(x float64) float64 { return f.Intercept + f.Slope*x }

// Residual is the signed distance in y between an analysis and the line.
func (f Fit) Residual(p Point) float64 { return p.Y - f.Predict(p.X) }

// Worst is the index of the analysis that sits furthest from the line measured
// in units of its own y uncertainty, and that distance. It answers -1 when
// there are no residuals to look at.
func (f Fit) Worst(points []Point) (int, float64) {
	if len(points) != len(f.Residuals) {
		return -1, 0
	}
	best, bestZ := -1, -1.0
	for i, p := range points {
		if p.SigmaY <= 0 {
			continue
		}
		z := math.Abs(f.Residuals[i] / p.SigmaY)
		if z > bestZ {
			best, bestZ = i, z
		}
	}
	return best, bestZ
}

// String prints the line the way a fit summary line does.
func (f Fit) String() string {
	var b strings.Builder
	fmt.Fprintf(&b, "slope %.8g +/- %.4g, intercept %.8g +/- %.4g, mswd %.4g, n %d",
		f.Slope, f.SlopeErr, f.Intercept, f.InterceptErr, f.MSWD, f.N)
	return b.String()
}

// Line works out the line through the analyses. Every analysis must carry
// positive uncertainties in both coordinates, because an uncertainty of zero is
// an infinite weight and would silently decide the answer on its own.
func Line(points []Point) (Fit, error) { return fit(points) }

func fit(points []Point) (Fit, error) {
	if len(points) < 3 {
		return Fit{}, fmt.Errorf("%w: got %d", ErrTooFewPoints, len(points))
	}
	for i, p := range points {
		if p.SigmaX <= 0 {
			return Fit{}, fmt.Errorf("%w: analysis %d (%s) has sigma_x %g",
				ErrNonPositiveSigma, i+1, label(p, i), p.SigmaX)
		}
		if p.SigmaY <= 0 {
			return Fit{}, fmt.Errorf("%w: analysis %d (%s) has sigma_y %g",
				ErrNonPositiveSigma, i+1, label(p, i), p.SigmaY)
		}
		if p.Corr <= -1 || p.Corr >= 1 {
			return Fit{}, fmt.Errorf("%w: analysis %d (%s) has r %g",
				ErrBadCorrelation, i+1, label(p, i), p.Corr)
		}
	}

	slope, err := startingSlope(points)
	if err != nil {
		return Fit{}, err
	}

	weights := make([]float64, len(points))
	betas := make([]float64, len(points))
	settled := false
	passes := 0
	var centroidX, centroidY float64
	for passes = 1; passes <= MaxIterations; passes++ {
		sumW := 0.0
		sumWX := 0.0
		sumWY := 0.0
		for i, p := range points {
			wx := 1 / (p.SigmaX * p.SigmaX)
			wy := 1 / (p.SigmaY * p.SigmaY)
			// The weight of an analysis is the reciprocal of the variance the line
			// sees at it: sigma_y squared plus b squared times sigma_x squared, less
			// the covariance term. Written with the reciprocals that is
			// wx*wy/(wx + b^2*wy - 2*b*r*sqrt(wx*wy)).
			denom := wx + slope*slope*wy - 2*slope*p.Corr*math.Sqrt(wx*wy)
			if denom <= 0 || math.IsNaN(denom) {
				return Fit{}, fmt.Errorf("%w: analysis %d (%s) gives a non-positive weight",
					ErrDegenerate, i+1, label(p, i))
			}
			w := wx * wy / denom
			weights[i] = w
			sumW += w
			sumWX += w * p.X
			sumWY += w * p.Y
		}
		if sumW == 0 {
			return Fit{}, ErrDegenerate
		}
		centroidX = sumWX / sumW
		centroidY = sumWY / sumW

		numer, denomSum := 0.0, 0.0
		for i, p := range points {
			wx := 1 / (p.SigmaX * p.SigmaX)
			wy := 1 / (p.SigmaY * p.SigmaY)
			u := p.X - centroidX
			v := p.Y - centroidY
			beta := weights[i] * (u/wy + slope*v/wx - (slope*u+v)*p.Corr/math.Sqrt(wx*wy))
			betas[i] = beta
			numer += weights[i] * beta * v
			denomSum += weights[i] * beta * u
		}
		if denomSum == 0 {
			return Fit{}, ErrDegenerate
		}
		next := numer / denomSum
		change := math.Abs(next - slope)
		scale := math.Abs(next)
		if scale < 1 {
			scale = 1
		}
		slope = next
		if change/scale < Tolerance {
			settled = true
			break
		}
	}
	if !settled {
		return Fit{}, fmt.Errorf("%w after %d passes", ErrNoConvergence, MaxIterations)
	}

	out := Fit{N: len(points), Slope: slope, Iterations: passes,
		CentroidX: centroidX, CentroidY: centroidY}
	out.Intercept = centroidY - slope*centroidX

	// The slope uncertainty comes from the spread of the adjusted x values about
	// their weighted centroid; the intercept uncertainty follows from it.
	sumW := 0.0
	sumWAdj := 0.0
	for i := range points {
		sumW += weights[i]
		sumWAdj += weights[i] * (centroidX + betas[i])
	}
	adjCentroid := sumWAdj / sumW
	sumWU2 := 0.0
	for i := range points {
		u := centroidX + betas[i] - adjCentroid
		sumWU2 += weights[i] * u * u
	}
	if sumWU2 <= 0 {
		return Fit{}, ErrDegenerate
	}
	out.SlopeErr = math.Sqrt(1 / sumWU2)
	out.InterceptErr = math.Sqrt(1/sumW + adjCentroid*adjCentroid/sumWU2)

	out.Residuals = make([]float64, len(points))
	chi2 := 0.0
	for i, p := range points {
		out.Residuals[i] = p.Y - (out.Intercept + out.Slope*p.X)
		chi2 += weights[i] * out.Residuals[i] * out.Residuals[i]
	}
	out.MSWD = chi2 / float64(len(points)-2)
	return out, nil
}

// startingSlope is the ordinary least squares slope, which is close enough to
// start the refinement from.
func startingSlope(points []Point) (float64, error) {
	n := float64(len(points))
	sx, sy, sxx, sxy := 0.0, 0.0, 0.0, 0.0
	for _, p := range points {
		sx += p.X
		sy += p.Y
		sxx += p.X * p.X
		sxy += p.X * p.Y
	}
	denom := n*sxx - sx*sx
	if denom == 0 {
		return 0, fmt.Errorf("%w: every analysis has the same x", ErrDegenerate)
	}
	return (n*sxy - sx*sy) / denom, nil
}

func label(p Point, i int) string {
	if p.Label != "" {
		return p.Label
	}
	return fmt.Sprintf("#%d", i+1)
}
