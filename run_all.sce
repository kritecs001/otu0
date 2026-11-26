// Open this script in SciNotes and execute it in desktop Scilab.
// To run only selected diagrams, edit selectedModels, for example [4 7 9].
selectedModels = 1:9;
mode(-1);
loadXcosLibs();
loadScicos();
labFolder = get_absolute_file_path("run_all.sce");

for modelNumber = selectedModels
    fileName = labFolder + msprintf("lab0_%02d.zcos", modelNumber);
    diagram = xcosDiagramToScilab(fileName);
    for blockIndex = 1:length(diagram.objs)
        obj = diagram.objs(blockIndex);
        if typeof(obj) == "Block" then
            if obj.gui == "CSCOPE" then
                // Reserve a separate scope window for each diagram in this run.
                scopeWindow = 32000 + modelNumber;
                obj.graphics.exprs(2) = string(scopeWindow);
                obj.model.ipar(1) = scopeWindow;
                diagram.objs(blockIndex) = obj;
            end
        end
    end

    clear lab_trace;
    [info, ok] = xcos_simulate(diagram, 4);
    if ~ok | ~isdef("lab_trace") then
        error(msprintf("Model %02d did not produce a trace.", modelNumber));
    end
    time = lab_trace.time(:);
    values = matrix(lab_trace.values, length(time), -1);
    if length(time) <> 1000 then
        error(msprintf("Unexpected number of samples for model %02d.", modelNumber));
    end
    if max(abs(time - (1e-6 + 0.01 * (0:999)'))) > 1e-9 then
        error(msprintf("Unexpected sample times for model %02d.", modelNumber));
    end

    inputStep = ones(time);
    sampleIndex = floor((time + 1e-9) / 0.2);
    delayedStep = bool2s(sampleIndex >= 1);
    select modelNumber
    case 1 then expected = time;
    case 2 then expected = delayedStep;
    case 3 then expected = 1 - exp(-time);
    case 4 then expected = modulo(sampleIndex, 2);
    case 5 then expected = time.^2 / 2;
    case 6 then expected = 1 - cos(time);
    case 7 then expected = [1 - sin(time), -cos(time)];
    case 8 then expected = [time, inputStep];
    case 9 then expected = [delayedStep, inputStep];
    end
    maxError = max(abs(values - expected));
    mprintf("Model %02d | %d samples | t_end = %.6f s | max error = %.3e\n", ..
        modelNumber, length(time), time($), maxError);
    if maxError > 2e-5 then
        error(msprintf("The numerical comparison failed for model %02d.", modelNumber));
    end
end
