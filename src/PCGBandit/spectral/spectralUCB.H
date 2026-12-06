// Full-basis SpectralUCB (Kocak et al., JMLR 2020) for solver costs.
const bool normalizeLosses = controlDict_.getOrDefault<Switch>("normalizeLosses", true);

scalar t = learningDict.getOrAdd<scalar>("t", 0.0);

if (t == 0.0) {
    const scalar lambda = controlDict_.getOrDefault<scalar>("lambda", 0.1);
    if (!std::isfinite(lambda) || lambda <= 0) {
        FatalErrorInFunction << "lambda must be finite and positive"
            << exit(FatalError);
    }

    // In arm coordinates the prior precision is L + lambda*I.
    const LLTMatrix<scalar> chol = graphLaplacian
    (
        similarityMatrix(preconditionerDicts, controlDict_)
    ).cholLapPlusProb(scalarField(d, 0.0), 1.0, lambda);

    SquareMatrix<scalar>& inverse = learningDict.emplace<SquareMatrix<scalar>>
    (
        "inverse", d
    );
    scalarField unit(d, 0.0), column(d);
    for (label arm = 0; arm < d; ++arm) {
        unit[arm] = 1;
        chol.solve(column, unit);
        unit[arm] = 0;
        for (label row = arm; row < d; ++row) {
            inverse(row, arm) = inverse(arm, row) = column[row];
        }
    }
    learningDict.emplace<scalarField>("muhat", d, 0.0);
    if (normalizeLosses) {
        learningDict.emplace<scalar>("scale", 0.0);
    }
    t += 1.0;
    learningDict.set<scalar>("t", t);
} else {
    const scalar loss = learningDict.get<scalar>("loss");
    if (loss > 0 && std::isfinite(loss)) {
        if (normalizeLosses) {
            scalar& scale = learningDict.get<scalar>("scale");
            scale += (loss - scale)/t;
        }

        // The one-hot feedback updates the inverse via Sherman–Morrison.
        SquareMatrix<scalar>& inverse = learningDict.get<SquareMatrix<scalar>>("inverse");
        scalarField& muhat = learningDict.get<scalarField>("muhat");
        const label previous = learningDict.get<label>("i");
        scalarField column(d);
        forAll(column, row) {
            column[row] = inverse(row, previous);
        }
        const scalar denominator = 1 + column[previous];
        const scalar correction = (loss - muhat[previous])/denominator;
        forAll(muhat, row) {
            muhat[row] += correction*column[row];
            const scalar weight = column[row]/denominator;
            for (label col = 0; col <= row; ++col) {
                const scalar value = inverse(row, col) - weight*column[col];
                inverse(row, col) = inverse(col, row) = value;
            }
        }
        t += 1.0;
        learningDict.set<scalar>("t", t);
    }
}

const scalar c = controlDict_.getOrDefault<scalar>("c", 0.01);
if (!std::isfinite(c) || c < 0) {
    FatalErrorInFunction << "c must be finite and nonnegative"
        << exit(FatalError);
}

// Minimize the lower confidence bound on cost, with reward = -cost.
const SquareMatrix<scalar>& inverse = learningDict.get<SquareMatrix<scalar>>("inverse");
const scalarField& muhat = learningDict.get<scalarField>("muhat");
const scalar scale = t > 1.0 && normalizeLosses ? learningDict.get<scalar>("scale") : 1.0;
i = 0;
scalar best = std::numeric_limits<scalar>::infinity();
forAll(muhat, arm) {
    const scalar width = sqrt(max(scalar(0), inverse(arm, arm)));
    const scalar score = muhat[arm]/scale - c*width;
    if (score < best) {
        best = score;
        i = arm;
    }
}
learningDict.set<label>("i", i);
