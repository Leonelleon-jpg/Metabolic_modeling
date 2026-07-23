function [estatus, model_ayuno, Resultados] = validationLevel2(model, idx_res, Resultados)
    arguments
        model
        idx_res = 1
        Resultados = struct() % Recibe los resultados del Nivel 1
    end
    
    estatus = 1;
    model_ayuno = model;
    
    % =====================================================================
    % 1. CONFIGURACIÓN DEL ENTORNO DE AYUNO FISIOLÓGICO
    % =====================================================================
    
    % A. Bloquear el consumo de glucosa (El hígado en ayuno es exportador, no consumidor)
    % Aseguramos que el límite inferior sea 0 (no puede entrar), pero dejamos el superior abierto (puede salir)
    idx_glc = strcmp(model_ayuno.rxns, 'EX_glc_D[e]');
    if any(idx_glc)
        model_ayuno.lb(idx_glc) = 0; 
    end
    
    % B. Abrir precursores y cofactores (Permitir entrada ilimitada o fisiológica)
    % Lactato y alanina (GNG), Palmitato (Energía), O2 (Respiración)
    precursores = {'EX_lac_L[e]', 'EX_ala_L[e]', 'EX_hdca[e]', 'EX_o2[e]', ...
                   'EX_h2o[e]', 'EX_pi[e]', 'EX_h[e]'};
                   
    for i = 1:length(precursores)
        idx_prec = strcmp(model_ayuno.rxns, precursores{i});
        if any(idx_prec)
            model_ayuno.lb(idx_prec) = -1000; % Permitir entrada libre
        end
    end
    
    % C. Garantizar el límite mínimo de mantenimiento celular (ATP)
    rxn_ATP_candidatas = {'DM_atp_c_', 'DM_atp[c]', 'ATPM'};
    rxn_ATP = '';
    for k = 1:length(rxn_ATP_candidatas)
        if ismember(rxn_ATP_candidatas{k}, model_ayuno.rxns)
            rxn_ATP = rxn_ATP_candidatas{k};
            model_ayuno = changeRxnBounds(model_ayuno, rxn_ATP, 1, 'l'); % Requisito vital
            break;
        end
    end
    
    % =====================================================================
    % 2. PRUEBA DE FACTIBILIDAD MATEMÁTICA (FBA Clásico)
    % =====================================================================
    
    % Usamos la demanda de ATP o una reacción neutra como función objetivo rápida
    % Solo queremos saber si el 'solver' encuentra un estado válido.
    if ~isempty(rxn_ATP)
        model_ayuno = changeObjective(model_ayuno, rxn_ATP);
    end
    
    % Desactivamos temporalmente las advertencias de COBRA para una salida limpia
    warning('off', 'all');
    sol = optimizeCbModel(model_ayuno, 'max');
    warning('on', 'all');
    
    % =====================================================================
    % 3. EVALUACIÓN DE ESTATUS
    % =====================================================================
    
    % sol.stat == 1 significa que Gurobi encontró una solución factible
    if sol.stat == 1 && sol.obj > 0
        Resultados.Factible_Ayuno(idx_res) = 1;
        Resultados.Estado{idx_res} = 'Nivel 2 Superado (Factible)';
    else
        Resultados.Factible_Ayuno(idx_res) = 0;
        Resultados.Estado{idx_res} = 'Fallo Nivel 2: Inviable matemáticamente';
        estatus = 0;
        fprintf('  -> FALLO TERMODINÁMICO: El modelo no puede sostener el estado de ayuno.\n');
    end
end