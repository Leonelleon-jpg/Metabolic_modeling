%%
clear; clc;
%% Inicializar
global CBTDIR
if isempty(CBTDIR)
    initCobraToolbox(false);
end

warning('off', 'MATLAB:table:RowsAddedExistingVars');
changeCobraSolver('gurobi', 'all', 0);

% --- CONFIGURACIÓN DE DIRECTORIOS ---
dataInputFolder = ['C:' filesep 'Users' filesep 'leole' filesep 'Documents' filesep 'Thesis_models'...
filesep 'Transcripts_Thesis' filesep];
midPath = ['modelos_threshold4_curaFalse_validationOld' filesep 'Todos'];
modelosFolder = fullfile(dataInputFolder, midPath);
resultadosFolder = fullfile(dataInputFolder, 'resultados_validacion');

if ~exist(resultadosFolder, 'dir'), mkdir(resultadosFolder); end

carpetasModelos = dir(modelosFolder);
carpetasModelos = carpetasModelos([carpetasModelos.isdir]);
carpetasModelos = carpetasModelos(~ismember({carpetasModelos.name}, {'.', '..'}));
numModelos = length(carpetasModelos);

fprintf('Iniciando Evaluación por Niveles (1 al 6) de %d modelos...\n', numModelos);

% Inicializar estructura de resultados (Evita errores de asignación indexada)
Resultados = struct();
idx_res = 1; 

% Variables para el Mapeo Universal de Clustering
TodasLasReacciones = {};
DatosPacientes = {};
nombresClustering = {};
rxn_ATP_candidatas = {'biomass_maintenance', 'ATPM', 'DM_atp[c]'};

for i = 1:numModelos

    nombrePaciente = carpetasModelos(i).name;
    
    archivosMat = dir(fullfile(modelosFolder, nombrePaciente, '*.mat'));
    
    if isempty(archivosMat), continue; end
    
    
    % Nota: Si tienes un solo archivo .mat por carpeta, usa archivosMat(1).name
    load(fullfile(modelosFolder, nombrePaciente, archivosMat(3).name));
    
    if exist('Model', 'var')
    
        model = Model;
    
    else
    
        campos = fieldnames(model);
        model = temp.(campos{1});
    
    end
    
    fprintf('[%d/%d] Evaluando secuencialmente: %s... \n', i, numModelos, nombrePaciente);
    
    % Almacenar identificador básico
    Resultados.Paciente{idx_res, 1} = nombrePaciente;
    Resultados.Rxns_Totales(idx_res, 1) = length(model.rxns);
    
    % =====================================================================
    
    % EJECUCIÓN SUCESIVA DE LOS 6 NIVELES DE VALIDACIÓN
    
    % =====================================================================
    
    
    % --- NIVEL 1: Validación Estructural de Subsistemas ---
    [lvl1_ok, Resultados] = validationLevel1(model, idx_res, Resultados);
    
    
    % --- NIVEL 2: Factibilidad en Condiciones de Ayuno ---
    % Devuelve 'modelAyuno' configurado con las restricciones metabólicas de ayuno
    [lvl2_ok, modelAyuno, Resultados] = validationLevel2(model, idx_res, Resultados);
    
    
    if lvl2_ok
    
        % --- NIVEL 3: Tareas de Exportación (GNG, Urea, Cetonas) ---
        
        [lvl3_ok, Resultados] = validationLevel3(modelAyuno, idx_res, Resultados);
        
        
        % --- NIVEL 4: Marcadores y Capacidades de Función Hepática ---
        
        [lvl4_ok, Resultados] = validationLevel4(modelAyuno, idx_res, Resultados);
        
        
        % --- NIVEL 5: Simulación Fenotípica y Cálculo de Ratios ---
        
        [lvl5_ok, Resultados] = validationLevel5(modelAyuno, idx_res, Resultados);
        
        
        % --- NIVEL 6: Flux Variability Analysis (FVA de Rutas Productoras) ---
        
        [lvl6_ok, Resultados] = validationLevel6(modelAyuno, idx_res, Resultados);
        
        
        %%
        
        % --- EXTRACCIÓN DE FLUJOS PARA MATRIZ UNIVERSAL DE CLUSTERING ---
        
        % Reutilizamos el espacio óptimo de ayuno parsimonioso calculado en el Nivel 5
        
        %model.c(:) = 0;
        
        model.expressionRxns = -(log(model.expressionRxns) - max(log(model.expressionRxns)));
        
        model.expressionRxns(isnan(model.expressionRxns)) = 0;
        
        sol = optimizeCbModel(model, 'min', model.expressionRxns + abs(min(model.expressionRxns)) + 1e-6);
        
        %sol = optimizeCbModel(model, 'min', 1e-6);
        
        %%
        
        if sol.stat == 1 && ~isempty(sol.x)
        
            flujos_dict = containers.Map(modelAyuno.rxns, sol.x);
            DatosPacientes{end+1} = flujos_dict; 
            nombresClustering{end+1} = nombrePaciente;
            TodasLasReacciones = unique([TodasLasReacciones; modelAyuno.rxns]);
            
        end
        
        
        % Capturar métricas para la impresión en consola
        ratioGNG = Resultados.GNG_Ratio(idx_res);
        ratioCeto = Resultados.CETO_Ratio(idx_res);
        flujoATP = Resultados.ATP(idx_res);    
        estado = Resultados.Estado{idx_res};
        
    else
        
        % =====================================================================
        
        % LLENADO DE SEGURIDAD SI EL MODELO FALLA EN NIVEL 2 (Inviable)
        
        % =====================================================================
        
        Resultados.Produce_Glucosa(idx_res, 1) = 0; Resultados.FlujoMax_GNG(idx_res, 1) = 0;
        Resultados.Produce_Urea(idx_res, 1) = 0; Resultados.FlujoMax_Urea(idx_res, 1) = 0;
        Resultados.Produce_Cetonas(idx_res, 1) = 0; Resultados.FlujoMax_Ceto(idx_res, 1) = 0;
        Resultados.Func_G6Pase(idx_res, 1) = 0; Resultados.Flujo_G6Pase(idx_res, 1) = 0;
        Resultados.Func_PEPCK(idx_res, 1) = 0; Resultados.Flujo_PEPCK(idx_res, 1) = 0;
        Resultados.Func_CPS1(idx_res, 1) = 0; Resultados.Flujo_CPS1(idx_res, 1) = 0;
        Resultados.Func_OTC(idx_res, 1) = 0; Resultados.Flujo_OTC(idx_res, 1) = 0;
        Resultados.Func_HMGCS2(idx_res, 1) = 0; Resultados.Flujo_HMGCS2(idx_res, 1) = 0;
        Resultados.Funcion_Hepatica(idx_res,1) = 0;
        
        Resultados.GNG_Ratio(idx_res, 1) = NaN;
        Resultados.CETO_Ratio(idx_res, 1) = NaN;
        Resultados.Urea(idx_res, 1) = NaN;
        Resultados.ATP(idx_res, 1) = NaN;
        
        
        Resultados.FVA_Obligadas{idx_res, 1} = 'N/A';
        Resultados.FVA_Flexibles{idx_res, 1} = 'N/A';
        
        ratioGNG = NaN; ratioCeto = NaN; flujoATP = NaN;
        
        estado = Resultados.Estado{idx_res};
    
    end
    
    fprintf(' -> Resumen: GNG Ratio: %.2f | CETO Ratio: %.2f | ATP Maint: %.2f | Estatus: %s\n', ratioGNG, ratioCeto, flujoATP, estado);
    
    idx_res = idx_res + 1;

end

% --- CONSTRUCCIÓN ALINEADA DE LA MATRIZ DE CLUSTERING ---
fprintf('\nAlineando flujos en la Matriz Universal (%d reacciones totales)...\n', length(TodasLasReacciones));
MatrizClustering = NaN(length(nombresClustering), length(TodasLasReacciones));

for i = 1:length(nombresClustering)
    
    dict_paciente = DatosPacientes{i};
    
    for j = 1:length(TodasLasReacciones)
    
        rxn_actual = TodasLasReacciones{j};
        
        if isKey(dict_paciente, rxn_actual)
        
            % Flujos muy pequeños convertirlos directamente a 0
            
            if abs(dict_paciente(rxn_actual)) <= 9.9999e-7
            
                flux_rxn = 0;
            
            else
            
                flux_rxn = dict_paciente(rxn_actual);
            
            end
            
            MatrizClustering(i, j) = flux_rxn;
        
        end
    
    end

end

n_pacientes = idx_res - 1;
campos_res = fieldnames(Resultados);

for c = 1:numel(campos_res)
    campo = campos_res{c};
    vector_datos = Resultados.(campo);
    
    
    % 1. Forzar a que sea un vector columna vertical
    if isrow(vector_datos)
        vector_datos = vector_datos';
    end
    
    
    % 2. Rellenar si la columna es más corta que el total de pacientes
    
    if length(vector_datos) < n_pacientes
    
        if iscell(vector_datos)
        
            % Rellenar celdas de texto con strings vacíos
            vector_datos{n_pacientes, 1} = '';
        
        else
        
            % Rellenar arreglos numéricos con NaN
            vector_datos(length(vector_datos)+1 : n_pacientes, 1) = NaN;
            
        end
    
    end
   
    % Sobrescribir el campo corregido en la estructura
    Resultados.(campo) = vector_datos;

end

% =========================================================================

% Conversión segura de Struct a Tabla para almacenamiento
ResultadosTabla = struct2table(Resultados);

% Guardar Reporte y Datos
writetable(ResultadosTabla, fullfile(resultadosFolder, 'Reporte_Validacion_Completo.csv'));
save(fullfile(resultadosFolder, 'DatosClustering_Norma2.mat'), 'MatrizClustering', 'nombresClustering', 'TodasLasReacciones');

disp('=========================================================================');
disp('¡Tubería de Validación Concluida! Archivos CSV y .mat guardados con éxito.');
disp('========================================================================='); 