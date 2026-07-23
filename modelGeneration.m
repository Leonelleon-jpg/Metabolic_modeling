%%
clear; clc;
%% 0. Inicializar
global CBTDIR
if isempty(CBTDIR)
    initCobraToolbox(false);
end

changeCobraSolver('gurobi', 'all', 0);
% Número máximo de intentos por paciente
MAX_INTENTOS = 10;

%% 1. Cargar modelo genérico
[~, hostname] = system('hostname');
hostname = strtrim(hostname);

if strcmp(hostname, 'gpreciat')
    load("C:\Users\dange\Music\GIMI\04_plantillas_SOP\modelos\publicados\Recon3D_301_Thiele_2018\Recon3DModel_301_thermo.mat")
    genericModel = model;

elseif strcmp(hostname, 'Germans-MacBook-Pro.local')
    load('/Users/gpreciat/work/Drive/GIMI/04_plantillas_SOP/modelos/publicados/Recon3D_301_Thiele_2018/Recon3DModel_301_thermo.mat')
    genericModel = model;

else
    load("C:\Program Files\MATLAB\R2025a\toolbox\cobratoolbox-master\papers\2023_iDopaNeuro\Recon3DModel_301_xomics_input.mat")
    if exist('Recon3DModel', 'var')
        genericModel = Recon3DModel;
    elseif exist('Recon3D', 'var')
        genericModel = Recon3D;
    else
        genericModel = model;
    end

end

%% 2. Directorios

if strcmp(hostname, 'gpreciat')
    dataInputFolder = 'C:\Users\dange\Music\GIMI\01_posgrado\MCBCI_DiaFluxML\datos\modeloLiver';

elseif strcmp(hostname, 'Germans-MacBook-Pro.local')
    dataInputFolder = '/Users/gpreciat/work/Drive/GIMI/01_posgrado/MCBCI_DiaFluxML/datos/modeloLiver';

else
    dataInputFolder = ['C:' filesep 'Users' filesep 'leole' filesep 'Documents' filesep 'Thesis_models' filesep 'Transcripts_Thesis'];

end

% outputFolder BASE
outputFolder = fullfile(dataInputFolder, 'modelos');

if ~exist(outputFolder, 'dir'), mkdir(outputFolder); end

if ~exist(fullfile(outputFolder, 'Diabético'), 'dir'), mkdir(fullfile(outputFolder, 'Diabético')); end

if ~exist(fullfile(outputFolder, 'Hipertenso'), 'dir'), mkdir(fullfile(outputFolder, 'Hipertenso')); end

if ~exist(fullfile(outputFolder, 'Diabético_Hipertenso'), 'dir'), mkdir(fullfile(outputFolder, 'Diabético_Hipertenso')); end

%% 3. Bibliomics — cargar y preparar (una sola vez para todos los pacientes)

fprintf('Cargando bibliomics...\n');
%archivoExcel = fullfile(dataInputFolder, 'Hígado (homo sapiens).xlsx');
archivoExcel = fullfile(dataInputFolder, 'liverOmics.xlsx');
specificDataMaster = preprocessingOmicsModel(archivoExcel, 1, 1);

if ~isfield(specificDataMaster, 'inactiveGenes'), specificDataMaster.inactiveGenes = {}; end

if ~isfield(specificDataMaster, 'activeGenes'), specificDataMaster.activeGenes = {}; end

% --- Índices clínicos ---
diabetic = readtable(fullfile(dataInputFolder, 'Diabetic_index.csv'));
hypertensive = readtable(fullfile(dataInputFolder, 'Hypertensive_index.csv'));
diabetic_hypertensive = readtable(fullfile(dataInputFolder, 'Diabetic_and_Hypertensive_index.csv'));
control = readtable(fullfile(dataInputFolder, 'Control_index.csv'));

%% 4. param y Ajuste Físico del Modelo

param.debug = false;
param.printLevel = 0;
param.cobraSolver = 'gurobi';
param.modelExtractionAlgorithm = 'thermoKernel';
param.tissueSpecificSolver = 'thermoKernel';
param.transcriptomicThreshold = 4;
param.inactiveGenesTranscriptomics = true;
param.activeGenesApproach = 'oneRxnPerActiveGene';
param.curationOverOmics = false;
param.activeOverInactive = true;
param.nonCoreSinksDemands = 'closeAll';
param.boundsToRelaxExoMet = 'both';
param.findThermoConsistentFluxSubset = true;
param.closeIons = true;
param.closeUptakes = true;
param.sinkDMinactive = true;
param.TolMinBoundary = -1e4;
param.TolMaxBoundary = 1e4;
param.weightsFromOmics = true;
param.metabolomicWeights = 'mean';
feasTol = getCobraSolverParams('LP', 'feasTol');
param.boundPrecisionLimit = feasTol * 10;
param.fluxEpsilon = feasTol * 10;
param.fluxCCmethod = 'fastcc';

%% 5. Escanear TXT
databaseComplete = [dataInputFolder filesep 'database'];
files = dir(fullfile(databaseComplete, '*.txt'));
totalFiles = length(files);
fprintf('Procesando %d archivos TXT...\n', totalFiles);

% Contadores para resumen final
nExitosos = 0;
nFallidos = 0;
fallidos = {};

%% 6. Bucle principal

for i = 1:totalFiles
    fileName = files(i).name;
    [~, baseName, ~] = fileparts(fileName);
    
    isDiabetic = ~isempty(find(diabetic{:,1} == i, 1));
    isHypertensive = ~isempty(find(hypertensive{:,1} == i, 1));
    isDiabeticHypertensive = ~isempty(find(diabetic_hypertensive{:,1} == i, 1));
    isControl = ~isempty(find(control{:,1} == i, 1));
    
    if isDiabetic
        outputDir = fullfile(outputFolder, 'Diabético', baseName);
    elseif isHypertensive
        outputDir = fullfile(outputFolder, 'Hipertenso', baseName);
    elseif isDiabeticHypertensive
        outputDir = fullfile(outputFolder, 'Diabético_Hipertenso', baseName);
    %elseif isControl
        %outputDir = fullfile(outputFolder, 'Control', baseName);
    else
        fprintf('[%d/%d] Saltando (no es diabético ni hipertenso): %s\n', i, totalFiles, baseName);
        continue
    end
    
    modelFile = fullfile(outputDir, 'Model.mat');
    if exist(modelFile, 'file')
        fprintf('[%d/%d] Ya existe: %s. Saltando.\n', i, totalFiles, baseName);
        nExitosos = nExitosos + 1;
        continue;
    
    end
    
    if ~exist(outputDir, 'dir'), mkdir(outputDir); end
   
    % --- Leer transcriptómica ---
    
    transcriptomicData = readtable(fullfile(databaseComplete, fileName));
    transcriptomicData.genes = string(transcriptomicData.genes);
    specificData = specificDataMaster;
    specificData.transcriptomicData = transcriptomicData;
    
    modelGuardado = false;
    
    for intento = 1:MAX_INTENTOS
        param.workingDirectory = outputDir;
        param.diaryFilename = fullfile(outputDir, sprintf('%s_intento%d_diary.txt', datestr(now,30), intento));
        fprintf('[%d/%d] %s — intento %d/%d...\n', i, totalFiles, baseName, intento, MAX_INTENTOS);
        
        try
        
            [Model, modelGenerationReport] = XomicsToModel(genericModel, specificData, param);
            
            % 1. Verificar si el modelo está vacío
            if isempty(Model) || ~isfield(Model, 'rxns') || isempty(Model.rxns)
                fprintf(' Intento %d: modelo vacío, reintentando...\n', intento);
                continue
            end
            
            
            % =============================================================
            
            % 2. TRIBUNAL DE VALIDACIÓN
            
            % =============================================================
            
            ResultadosTmp = struct();
            
            [estatus1, ResultadosTmp] = validationLevel1(Model, 1, ResultadosTmp);
            
            [estatus2, ResultadosTmp] = validationLevel2(Model, 1, ResultadosTmp);
            
            [estatus3, ResultadosTmp] = validationLevel3(Model, 1, ResultadosTmp);
            
            [estatus4, ResultadosTmp] = validationLevel4(Model, 1, ResultadosTmp);
            
            
            % Solo avanzar si aprueba los 4 niveles
            
            if (estatus1 == 1) && (estatus2 == 1) && (estatus3 == 1) && (estatus4 == 1)
                save(modelFile, 'Model', 'modelGenerationReport');
                fprintf(' ✓ ÉXITO en intento %d: %s (%d rxns) [Niveles 1-4 Superados]\n', intento, baseName, length(Model.rxns));
                modelGuardado = true;
                nExitosos = nExitosos + 1;
                break; % Salir del bucle de intentos
            
            else
                fprintf(' ✗ Intento %d: Falló validación (N1:%d, N2:%d, N3:%d, N4:%d). Buscando otra topología...\n', intento, estatus1, estatus2, estatus3, estatus4);
                continue; % Obligar a thermoKernel a buscar otra red
            
            end
            
            % =============================================================
            
            
        catch ME
            fprintf(' Intento %d falló por error de solver: %s\n', intento, ME.message);
            errorMsg = ME.message;
            errorInfo = getReport(ME, 'extended', 'hyperlinks', 'off');
            logFile = fullfile(outputDir, sprintf('error_intento%d.txt', intento));
            fid = fopen(logFile, 'w');
            fprintf(fid, '%s\n\n%s', errorMsg, errorInfo);
            fclose(fid);
            pause(1);
        end
    end
    
    
    if ~modelGuardado
        fprintf(' [!] %s: Descartado tras %d intentos sin lograr viabilidad biológica.\n', baseName, MAX_INTENTOS);
        nFallidos = nFallidos + 1;
        fallidos{end+1} = baseName;
        fid = fopen(fullfile(outputDir, 'FALLO_TODOS_INTENTOS.txt'), 'w');
        fprintf(fid, 'Paciente: %s\nIntentos: %d\nFecha: %s\nMotivo: No superó validación biológica N1-N4.\n', baseName, MAX_INTENTOS, datestr(now));
        fclose(fid);
    end
   
    clear T transcriptomicData specificData;

end

%% 7. Resumen final
fprintf('\n========================================\n');
fprintf('EXTRACCIÓN COMPLETADA\n');
fprintf(' ✓ Exitosos: %d\n', nExitosos);
fprintf(' ✗ Fallidos: %d\n', nFallidos);

if ~isempty(fallidos)
    fprintf(' Pacientes fallidos:\n');
    for k = 1:length(fallidos)
        fprintf(' - %s\n', fallidos{k});
    end
end

fprintf('========================================\n'); 