function [estatus, Resultados] = validationLevel6(model_ayuno, idx_res, Resultados)
    arguments
        model_ayuno
        idx_res = 1
        Resultados = struct() % Recibe los resultados acumulados
    end
    
    estatus = 1;
    
    tol = 1e-4; % Tolerancia biológica para flujos significativos
    
    % --- 1. SELECCIÓN DE REACCIONES OBJETIVO PARA FVA ---
    % Evaluamos solo el Core que alimenta o compite con la producción de glucosa
    
    rxns_fva = {
        'EX_glc_D[e]'; 'G6PPer'; ... % Salida final
        'FBP'; 'PEPCK'; 'PEPCKm'; 'PCm'; ... % Gluconeogénesis irreversible
        'ENO'; 'PGM'; 'PGK'; 'GAPD'; 'TPI'; 'FBA'; 'PGI'; ... % Pasos reversibles
        'LDH_L'; 'EX_lac_L[e]'; 'PYRt2m'; ... % Ciclo de Cori y entrada mitocondrial
        'ALAt2r'; 'ASPTAm'; 'ASPTA'; 'MALtm' ... % Lanzadera Malato-Aspartato y Alanina
    };
    
    
    % Filtrar solo las que sobrevivieron a la extracción en este paciente
    rxns_presentes = rxns_fva(ismember(rxns_fva, model_ayuno.rxns));
    
    
    % --- 2. CONFIGURAR OBJETIVO: MAXIMIZAR GLUCOSA ---
    model_gng = changeObjective(model_ayuno, 'EX_glc_D[e]');
    
    
    % --- 3. EJECUTAR FVA AL 100% DEL ESTADO ÓPTIMO ---
    
    % 'allowLessThanOpt = 1.0' obliga a mantener el valor máximo de GNG.
    warning('off', 'all');
    [minFlux, maxFlux] = fluxVariability(model_gng, 1.0, 'max', rxns_presentes);
    warning('on', 'all');
    
    
    % --- 4. ANALIZAR Y CLASIFICAR LAS RUTAS ---
    
    rutas_obligadas = {};
    rutas_flexibles = {};
    rutas_inactivas = {};
    
    
    for r = 1:length(rxns_presentes)
        rxn_id = rxns_presentes{r};
        v_min = minFlux(r);
        v_max = maxFlux(r);
        
        
        % Almacenar rangos numéricos continuos (excelentes para clustering)
        col_min = ['FVA_min_', rxn_id];
        col_max = ['FVA_max_', rxn_id];
        col_min = matlab.lang.makeValidName(col_min);
        col_max = matlab.lang.makeValidName(col_max);
        
        Resultados.(col_min)(idx_res) = v_min;
        Resultados.(col_max)(idx_res) = v_max;
        
        % Clasificación fenotípica basada en los rangos
        
        if abs(v_min) > tol && abs(v_max) > tol && (sign(v_min) == sign(v_max))
            % El flujo está acorralado lejos del cero: la enzima es indispensable
            rutas_obligadas{end+1} = rxn_id;
        
        elseif v_min <= tol && v_max > tol
            % El rango incluye el cero pero puede activarse: ruta alternativa
            rutas_flexibles{end+1} = rxn_id;
    
        else
            % No se puede mover del cero en este estado óptimo
            rutas_inactivas{end+1} = rxn_id;
    
        end
    
    end
    
    
    % --- 5. ALMACENAR CARACTERÍSTICAS CATEGÓRICAS ---
    
    if ~isempty(minFlux)
        Resultados.FVA_Obligadas{idx_res} = strjoin(rutas_obligadas, ', ');
        Resultados.FVA_Flexibles{idx_res} = strjoin(rutas_flexibles, ', ');
        Resultados.Estado{idx_res} = 'Nivel 6 Superado (Rutas Esenciales Identificadas)';
    
    else
        Resultados.FVA_Obligadas{idx_res} = '';
        Resultados.FVA_Flexibles{idx_res} = '';
        Resultados.Estado{idx_res} = 'Fallo Nivel 6: Error en FVA';
        estatus = 0;
    
    end

end 