classdef IDTEA < Algorithm
% <Multi-task> <Single-objective> <None>

properties (SetAccess = private)
    pm = 0.5
    pn = 0.005
end

methods
    function Algo = IDTEA(varargin)
        Algo@Algorithm(varargin{:});
    end

    function Parameter = getParameter(Algo)
        Parameter = {'p_m', num2str(Algo.pm), ...
                     'p_n', num2str(Algo.pn)};
    end

    function setParameter(Algo, Parameter)
        probabilities = str2double(Parameter);

        Algo.pm = probabilities(1);
        Algo.pn = probabilities(2);
    end

    function run(Algo, Prob)
        n = 2 * Prob.N;
        dim = max(Prob.D);

        indexA = min(1:dim, Prob.D(1));
        indexB = min(1:dim, Prob.D(2));

        lowerA = Prob.Lb{1}(indexA);
        lowerB = Prob.Lb{2}(indexB);

        upperA = Prob.Ub{1}(indexA);
        upperB = Prob.Ub{2}(indexB);

        rangeA = upperA - lowerA;
        rangeB = upperB - lowerB;

        population = repmat(struct('A', [], 'B', [], ...
            'valueA', [], 'valueB', []), 1, n);

        for i = 1:n
            random = rand(2, dim);

            population(i).A = lowerA + rangeA .* random(1, :);
            population(i).B = lowerB + rangeB .* random(2, :);
        end

        decA = vertcat(population.A);
        decB = vertcat(population.B);

        valuesA = Prob.evaluate(decA(:, 1:Prob.D(1)), 1);
        valuesB = Prob.evaluate(decB(:, 1:Prob.D(2)), 2);

        for i = 1:n
            population(i).valueA = valuesA(i);
            population(i).valueB = valuesB(i);
        end

        Algo.FE = 2 * n;

        [~, idxA] = min(valuesA);
        [~, idxB] = min(valuesB);

        bestA = population(idxA);
        bestB = population(idxB);

        resultNum = max(1, round(Algo.Result_Num));

        thresholds = [(2:resultNum - 1) .* ...
            Prob.maxFE ./ resultNum, inf];

        nextCheckpoint = 1;

        while reportStatus(Algo, Prob, population, bestA, bestB)

            while Algo.FE >= thresholds(nextCheckpoint)
                nextCheckpoint = nextCheckpoint + 1;
            end

            offspring = population;
            nextPopulation = population;

            for i = 1:n

                child = crgso(population, i, ...
                    bestA, bestB, Algo.pm);

                child = oblGls(child, Algo.pn);

                child.A = randomBounds(child.A, ...
                    lowerA, upperA, rangeA);
                child.B = randomBounds(child.B, ...
                    lowerB, upperB, rangeB);

                offspring(i) = child;

            end

            % Batch evaluation
            decA = vertcat(offspring.A);
            decB = vertcat(offspring.B);

            valuesA = Prob.evaluate( ...
                decA(:, 1:Prob.D(1)), 1);

            valuesB = Prob.evaluate( ...
                decB(:, 1:Prob.D(2)), 2);

            worstValueA = -inf;
            worstValueB = -inf;

            worstA = 1;
            worstB = 1;
            for i = 1:n

                parent = population(i);
                child = offspring(i);

                child.valueA = valuesA(i);
                child.valueB = valuesB(i);

                Algo.FE = Algo.FE + 2;

                if Algo.FE < Prob.maxFE / 2
                    pc = 0.2;
                else
                    pc = 0.01;
                end

                improvesA = child.valueA < parent.valueA;
                improvesB = child.valueB < parent.valueB;

                if improvesA && improvesB

                    nextPopulation(i) = child;

                elseif improvesA

                    nextPopulation(i).A = child.A;
                    nextPopulation(i).valueA = child.valueA;

                elseif improvesB

                    nextPopulation(i).B = child.B;
                    nextPopulation(i).valueB = child.valueB;

                elseif rand < pc

                    nextPopulation(i) = child;

                end

                valueA = nextPopulation(i).valueA;
                valueB = nextPopulation(i).valueB;

                if valueA < bestA.valueA

                    bestA.A = nextPopulation(i).A;
                    bestA.valueA = valueA;

                end

                if valueB < bestB.valueB

                    bestB.B = nextPopulation(i).B;
                    bestB.valueB = valueB;

                end

                % Record worst individuals
                if valueA > worstValueA

                    worstValueA = valueA;
                    worstA = i;

                end

                if valueB > worstValueB

                    worstValueB = valueB;
                    worstB = i;

                end

                if i < n && ...
                        Algo.FE >= thresholds(nextCheckpoint)

                    reportStatus(Algo, Prob, ...
                        nextPopulation, bestA, bestB);

                    while Algo.FE >= thresholds(nextCheckpoint)
                        nextCheckpoint = nextCheckpoint + 1;
                    end

                end

            end

            nextPopulation(worstA).A = bestA.A;
            nextPopulation(worstA).valueA = bestA.valueA;

            nextPopulation(worstB).B = bestB.B;
            nextPopulation(worstB).valueB = bestB.valueB;

            population = nextPopulation;

        end

    end

end

end

function child = crgso(population, i, bestA, bestB, pm)

    child = population(i);

    if rand < pm

        if rand < 0.5

            % Inverse operator
            a = child.A;
            b = child.B;

            den = a .* a + 3 .* b .* b;
            den(a == 0 & b == 0) = 1;

            r = 1 ./ den;

            child.A = a .* r;
            child.B = -b .* r;

        else

            n = numel(population);

            donors = randperm(n - 1, 3);
            donors = donors + (donors >= i);

            x1 = population(donors(1));
            x2 = population(donors(2));
            x3 = population(donors(3));

            dA = x2.A - x3.A;
            dB = x2.B - x3.B;

            child.A = child.A + ...
                (x1.A .* dA - 3 .* x1.B .* dB);

            child.B = child.B + ...
                (x1.A .* dB + x1.B .* dA);

        end

    else

        n = numel(population);

        donor = randi(n - 1);
        donor = donor + (donor >= i);

        x1 = population(donor);

        child.A = child.A + bestA.A - x1.A;
        child.B = child.B + bestB.B - x1.B;

    end

end


function child = oblGls(child, pn)

    active = rand(1, numel(child.A)) < pn;
    m = nnz(active);

    if m > 0

        child.A(active) = -child.A(active) + randn(1, m);
        child.B(active) = -child.B(active) + randn(1, m);

    end

end


function values = randomBounds(values, lower, upper, range)

    outside = values < lower | values > upper;

    values(outside) = lower(outside) + ...
        range(outside) .* rand(1, nnz(outside));

end


function keepRunning = reportStatus(Algo, Prob, population, bestA, bestB)

    Algo.Best = { ...
        resultIndividual(bestA.A, bestA.valueA, ...
            Prob.Lb{1}, Prob.Ub{1}), ...
        resultIndividual(bestB.B, bestB.valueB, ...
            Prob.Lb{2}, Prob.Ub{2})};

    if Algo.Draw_Dec

        popA = drawingPopulation( ...
            vertcat(population.A), Prob.Lb{1}, Prob.Ub{1});

        popB = drawingPopulation( ...
            vertcat(population.B), Prob.Lb{2}, Prob.Ub{2});

        keepRunning = Algo.notTerminated(Prob, {popA, popB});

    else

        keepRunning = Algo.notTerminated(Prob);

    end

end


function individual = resultIndividual(values, objective, lower, upper)

    individual = Individual();

    individual.Dec = normalizeActiveDecisions(values, lower, upper);
    individual.Obj = objective;
    individual.Con = 0;
    individual.CV = 0;

end


function population = drawingPopulation(values, lower, upper)

    normalized = normalizeActiveDecisions(values, lower, upper);

    population = struct('Dec', num2cell(normalized, 2));

end


function normalized = normalizeActiveDecisions(values, lower, upper)

    active = values(:, 1:numel(lower));

    normalized = (active - lower) ./ (upper - lower);

end
