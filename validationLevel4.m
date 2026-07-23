function [estatus, Resultados] = validationLevel4(model, idx_res, Resultados)
    arguments
    model
    idx_res = 1
    Resultados = struct() % Recibe los resultados de los niveles anteriores
    end
    
    estatus = 1;
    umbral_flujo = 1e-4; % Tolerancia de flujo
    
    
    % =====================================================================
    
    % 1. DICCIONARIO DE ENZIMAS HEPÁTICAS (IDs de Recon3D)
    
    % =====================================================================
    
    enzimas = struct();
    
    
    % --- EL CORE CLÁSICO ---
    
    enzimas(1).nombre = 'G6Pase';
    enzimas(1).rxns = {'G6PPer'}; % Glucosa-6-fosfatasa
    
    enzimas(2).nombre = 'PEPCK';
    enzimas(2).rxns = {'PEPCK', 'PEPCKm'}; % Fosfoenolpiruvato carboxiquinasa
    
    enzimas(3).nombre = 'CPS1';
    enzimas(3).rxns = {'CBPSam'}; % Carbamoil-fosfato sintasa I (Amonio)
    
    enzimas(4).nombre = 'OTC';
    enzimas(4).rxns = {'OCBTm'}; % Ornitina transcarbamilasa
    
    enzimas(5).nombre = 'HMGCS2';
    enzimas(5).rxns = {'HMGCOASim'}; % Sintasa de Cetonas
    
    % --- LAS NUEVAS TAREAS DE ALTA ESPECIFICIDAD HEPÁTICA ---
    enzimas(6).nombre = 'Glucocinasa';
    enzimas(6).rxns = {'HEX4'}; % Hexocinasa IV (Sensor de glucosa)
    
    enzimas(7).nombre = 'CYP7A1_Bilis';
    enzimas(7).rxns = {'P4507A1r'}; % Colesterol 7-alfa-hidroxilasa (Exclusiva del hígado)
    
    enzimas(8).nombre = 'Metab_Alcohol';
    enzimas(8).rxns = {'ALCD2if', 'ALCD2yf', 'ALDD2x', 'ALDD2y'}; % ADH y ALDH
    
    enzimas(9).nombre = 'Detox_CYP450';
    enzimas(9).rxns = {'P4503A4', 'P4502E1', 'P4501A2r'}; % Principales citocromos xenobióticos
    
    enzimas(10).nombre = 'Metab_Fructosa';
    enzimas(10).rxns = {'KHK', 'FBA2'}; % Cetohexocinasa y Aldolasa B
    
    % Desactivar advertencias de COBRA temporalmente
    
    warning('off', 'all');
    
    faltantes_funcionales = {};
    
    % =====================================================================
    
    % 2. PRUEBA DE FLUJO INTERNO (Capacidad Enzimática)
    
    % =====================================================================
    
    for e = 1:length(enzimas)
    
    flujo_maximo = 0;
    
    
    % Probamos cada isoforma disponible para esta enzima
    
    for r = 1:length(enzimas(e).rxns)
        rxn_id = enzimas(e).rxns{r};
        
        % Solo probamos si la reacción sobrevivió a la poda estructural
        if ismember(rxn_id, model.rxns)
            model_test = changeObjective(model, rxn_id);
            sol_test = optimizeCbModel(model_test, 'max');
            
            if sol_test.stat == 1 && sol_test.obj > flujo_maximo
                flujo_maximo = sol_test.obj;
            end

        end
    
    end
    
    
    % Evaluación de la enzima
    col_bool = ['Func_', enzimas(e).nombre];
    col_flux = ['Flujo_', enzimas(e).nombre];
    
    if flujo_maximo > umbral_flujo
        Resultados.(col_bool)(idx_res) = 1;
        Resultados.(col_flux)(idx_res) = flujo_maximo;
    
    else
        Resultados.(col_bool)(idx_res) = 0;
        Resultados.(col_flux)(idx_res) = 0;
        faltantes_funcionales{end+1} = enzimas(e).nombre;
    
    end
    
    end
    
    
    warning('on', 'all');
    
    
    % =====================================================================
    
    % 3. VEREDICTO DEL NIVEL 4
    
    % =====================================================================
    
    % Exigimos un 80% de cumplimiento o que las 5 principales (Core) estén activas
    core_faltantes = intersect(faltantes_funcionales, {'G6Pase', 'PEPCK', 'CPS1', 'OTC', 'HMGCS2'});
    
    if isempty(core_faltantes)
        Resultados.Funcion_Hepatica(idx_res) = 1;
        Resultados.Estado{idx_res} = 'Nivel 4 Superado (Fenotipo Hepático Maduro)';
    
    else
        Resultados.Funcion_Hepatica(idx_res) = 0;
        Resultados.Estado{idx_res} = 'Fallo Nivel 4: Fenotipo Hepático Incompleto';
        estatus = 0;
        fprintf(' -> FALLO TAREA INTERNA: El hígado perdió funciones críticas: %s.\n', strjoin(faltantes_funcionales, ', '));
    
    end

end