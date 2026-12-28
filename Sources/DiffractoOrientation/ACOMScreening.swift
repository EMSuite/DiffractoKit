//
//  ACOMScreening.swift
//  Role: a fast bound on every template's score, so that `ACOMMatcher` computes the reference correlation only for the
//        templates that can still win. It moves no number: what it returns decides which templates are computed, never a score.
//
//  Why a template is cheap to bound. The polar images are real, so half of each ring's spectrum repeats the other half, and
//  the forward and the mirrored pass are two sums of the same four products. They are blurred along the azimuth, so the high
//  harmonics hold next to nothing; with the flat excitation model every template is π-periodic, so the odd harmonics hold
//  nothing either. The screen keeps the harmonics that hold something and gets both passes from one short inverse FFT.
//
//  The bound. Images have unit norm, so a score is a sum whose absolute terms add up to at most 1 (Cauchy-Schwarz, Parseval).
//  The pattern's norm is checked. A template misses it only when it holds no spot (it scores 0), or when its weights are near
//  Float32's smallest numbers, which touches `roundoff` alone and stayed far inside it when tried.
//  The screened score of a template therefore differs from the reference's by at most
//    - what the dropped harmonics could add: over the dropped k, |E_k| times the largest |T_k| of any template, and
//    - the rounding of the two computations in Float32, `roundoff`.
//  `margin` is their sum. A template screened more than two margins below the best screened score cannot hold the best score.
//

import Foundation
import ImagoFFT

/// The harmonics of a template library that matter, laid out for one pass over the rings, and the bound that goes with them.
package final class ACOMScreen: Sendable {
    private typealias Lanes = SIMD8<Float>

    private let azimuthal: Int
    private let rings: Int
    private let templates: Int
    /// The kept harmonics are the multiples k = `step`, 2 `step`, ... `step` · `harmonics` (each at most `azimuthal` / 2).
    private let step: Int
    private let harmonics: Int
    /// `harmonics` in whole vectors.
    private let blocks: Int
    /// `[template][block][ring]`, eight harmonics each, real then imaginary.
    private let spectra: [Lanes]
    /// Per harmonic 0 ... `azimuthal` / 2: the largest norm over the rings of any template; 0 for the kept ones.
    private let droppedNorms: [Float]
    private let fft: FFT1D
    private let roundoff: Float

    /// A harmonic whose share of every template's energy is below this is dropped. It sets speed only: `margin` counts what is dropped.
    private static let negligibleEnergy: Float = 4e-6

    /// nil when the screen would keep nothing or has no FFT plan; the matcher then computes every template.
    package init?(library: ACOMTemplateLibrary) {
        let na = library.geometry.nAzimuthal, nr = library.geometry.nRadial, count = library.count, half = na / 2
        guard count > 0, na >= 8 else { return nil }
        // The largest energy of any template in each harmonic (both halves of the spectrum), as a share of the unit norm.
        var energy = [Float](repeating: 0, count: half + 1)
        library.templateFFTRe.withUnsafeBufferPointer { re in
            library.templateFFTIm.withUnsafeBufferPointer { im in
                for t in 0..<count {
                    for k in 0...half {
                        var sum: Float = 0
                        for r in 0..<nr {
                            let i = (t * nr + r) * na + k
                            sum += re[i] * re[i] + im[i] * im[i]
                        }
                        energy[k] = max(energy[k], sum * (k == 0 || k == half ? 1 : 2) / Float(na))
                    }
                }
            }
        }
        // A template that is not a number passes unseen (`max` keeps the other value); it wins nothing in either computation.
        guard energy.allSatisfy(\.isFinite) else { return nil }
        let kept = (1...half).filter { energy[$0] > Self.negligibleEnergy }
        guard let highest = kept.last else { return nil }
        // Every kept harmonic is a multiple of `step`, a power of two, so the screened correlation repeats `step` times a turn.
        var step = 1
        while step * 2 * Lanes.scalarCount <= na / 2, kept.allSatisfy({ $0 % (2 * step) == 0 }) { step *= 2 }
        let harmonics = highest / step, blocks = (harmonics + Lanes.scalarCount - 1) / Lanes.scalarCount
        guard let fft = FFT1D(n: na / step) else { return nil }
        for h in 1...harmonics { energy[h * step] = 0 }

        var spectra = [Lanes](repeating: Lanes(), count: count * blocks * nr * 2)
        library.templateFFTRe.withUnsafeBufferPointer { re in
            library.templateFFTIm.withUnsafeBufferPointer { im in
                for t in 0..<count {
                    for r in 0..<nr {
                        for h in 0..<harmonics {
                            let i = (t * nr + r) * na + (h + 1) * step
                            let o = ((t * blocks + h / Lanes.scalarCount) * nr + r) * 2
                            spectra[o][h % Lanes.scalarCount] = re[i]
                            spectra[o + 1][h % Lanes.scalarCount] = im[i]
                        }
                    }
                }
            }
        }
        azimuthal = na
        rings = nr
        templates = count
        self.step = step
        self.harmonics = harmonics
        self.blocks = blocks
        self.spectra = spectra
        self.fft = fft
        droppedNorms = energy.map { $0.squareRoot() }
        // Each score is one sum over the rings and an FFT: at most 2 · rings + c · log2(n) roundings touch a term, for the reference
        // and for the screen, and the two spectra carry their own FFT's.
        roundoff = 16 * Float.ulpOfOne / 2 * Float(nr + 4 * na.trailingZeroBitCount)
    }

    /// Every template's larger score of the two passes, each within `margin` of the reference's, for the ring spectra of one
    /// pattern (`ACOMMatcher.experimentalFFT`). nil when the pattern's spectrum is not a unit image's (no weight, not finite).
    package func scores(experimentalRe: [Float], experimentalIm: [Float]) -> (values: [Float], margin: Float)? {
        let na = azimuthal, nr = rings, half = na / 2, width = Lanes.scalarCount, n = na / step
        var pattern = [Lanes](repeating: Lanes(), count: blocks * nr * 2)
        var margin = roundoff
        var total: Float = 0
        for k in 0...half {
            var sum: Float = 0
            for r in 0..<nr {
                let a = experimentalRe[r * na + k], b = experimentalIm[r * na + k]
                sum += a * a + b * b
            }
            sum *= (k == 0 || k == half ? 1 : 2) / Float(na)
            total += sum
            margin += droppedNorms[k] * sum.squareRoot()
        }
        guard abs(total - 1) < 0.01 else { return nil }
        for r in 0..<nr {
            for h in 0..<harmonics {
                let o = (h / width * nr + r) * 2
                pattern[o][h % width] = experimentalRe[r * na + (h + 1) * step]
                pattern[o + 1][h % width] = experimentalIm[r * na + (h + 1) * step]
            }
        }
        var values = [Float](repeating: 0, count: templates)
        var re = [Float](repeating: 0, count: n), im = re
        var sums = [Lanes](repeating: Lanes(), count: 4 * blocks)
        let scale = 1 / Float(na)
        for t in 0..<templates {
            multiply(template: t, by: pattern, into: &sums)
            place(sums, re: &re, im: &im)
            fft.transform(re: &re, im: &im, forward: false)
            values[t] = largest(re, im) * scale
        }
        return (values, margin)
    }

    /// The spectra of the forward and the mirrored correlation, summed over the rings: conj(E)·T, then E·T, four vectors a block.
    private func multiply(template t: Int, by pattern: [Lanes], into sums: inout [Lanes]) {
        let nr = rings, blocks = blocks
        spectra.withUnsafeBufferPointer { spectra in
            pattern.withUnsafeBufferPointer { pattern in
                sums.withUnsafeMutableBufferPointer { sums in
                    for b in 0..<blocks {
                        var rr = Lanes(), ii = Lanes(), ri = Lanes(), ir = Lanes()
                        let template = (t * blocks + b) * nr * 2, own = b * nr * 2
                        for r in 0..<nr {
                            let er = pattern[own + 2 * r], ei = pattern[own + 2 * r + 1]
                            let tr = spectra[template + 2 * r], ti = spectra[template + 2 * r + 1]
                            rr += er * tr
                            ii += ei * ti
                            ri += er * ti
                            ir += ei * tr
                        }
                        sums[4 * b] = rr + ii
                        sums[4 * b + 1] = ri - ir
                        sums[4 * b + 2] = rr - ii
                        sums[4 * b + 3] = ri + ir
                    }
                }
            }
        }
    }

    /// Both correlations are real, so F + i M goes through one inverse transform: F comes out real, M imaginary. This writes the
    /// transform's input, with the negative harmonics as the conjugates.
    private func place(_ sums: [Lanes], re: inout [Float], im: inout [Float]) {
        let width = Lanes.scalarCount, n = azimuthal / step
        sums.withUnsafeBufferPointer { sums in
            re.withUnsafeMutableBufferPointer { re in
                im.withUnsafeMutableBufferPointer { im in
                    for k in 0..<n { re[k] = 0; im[k] = 0 }
                    for k in 1...harmonics {
                        let b = 4 * ((k - 1) / width), lane = (k - 1) % width
                        let fr = sums[b][lane], fi = sums[b + 1][lane], mr = sums[b + 2][lane], mi = sums[b + 3][lane]
                        if 2 * k == n {
                            re[k] = fr
                            im[k] = mr
                        } else {
                            re[k] = fr - mi
                            im[k] = fi + mr
                            re[n - k] = fr + mi
                            im[n - k] = mr - fi
                        }
                    }
                }
            }
        }
    }

    /// The largest value of either array.
    private func largest(_ re: [Float], _ im: [Float]) -> Float {
        var best = Lanes(repeating: -.greatestFiniteMagnitude)
        re.withUnsafeBytes { re in
            im.withUnsafeBytes { im in
                for o in stride(from: 0, to: re.count, by: MemoryLayout<Lanes>.size) {
                    best.replace(with: re.loadUnaligned(fromByteOffset: o, as: Lanes.self), where: re.loadUnaligned(fromByteOffset: o, as: Lanes.self) .> best)
                    best.replace(with: im.loadUnaligned(fromByteOffset: o, as: Lanes.self), where: im.loadUnaligned(fromByteOffset: o, as: Lanes.self) .> best)
                }
            }
        }
        return best.max()
    }
}
