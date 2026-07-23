function [estatus, Resultados] = validationLevel5(model, idx_res, Resultados)
    arguments
        model
        idx_res = 1
        Resultados = struct() % Recibe los resultados del Nivel 4
    end
    
    estatus = 1;
    
    % --- 1. DICCIONARIO LOCAL DE REACCIONES ---
    rxn_Glucosa = 'EX_glc_D[e]';
    rxn_Lactato = 'EX_lac_L[e]';
    rxn_Alanina = 'EX_ala_L[e]';
    rxn_Palmitato = 'EX_hdca[e]';
    rxn_Acetoacetato = 'EX_acac[e]';
    rxn_BetaHidroxi = 'EX_bhb[e]';
    rxn_Urea = 'EX_urea[e]';
    rxn_ATP_candidatas = {'DM_atp_c_', 'DM_atp[c]', 'ATPM'};
    
    % --- 3. OPTIMIZACIÓN (Parsimonious FBA) ---
    
    % Al poner 'c' en 0 y usar 1e-6, obligas a COBRA a minimizar
    
    % la suma de todos los flujos (Norm-1 o Norm-2) manteniendo los límites.
    
    model.c(:) = 0;
    
    warning('off', 'all');
    sol = optimizeCbModel(model, 'min', 1e-6);
    warning('on', 'all');
    
    % --- 2. FUNCIÓN ANÓNIMA PARA EXTRACCIÓN SEGURA DE FLUJOS ---
    % Si la reacción no existe en el modelo, devuelve 0 en lugar de colapsar
    get_flux = @(rxn_id) sum(sol.x(strcmp(model.rxns, rxn_id)));
    
    
    % --- 4. EXTRACCIÓN DE FENOTIPOS ---
    
    if sol.stat == 1 && ~isempty(sol.x)
        % Extraer todos los flujos usando la función segura
        flujo_glc = get_flux(rxn_Glucosa);
        flujo_lac = get_flux(rxn_Lactato);
        flujo_ala = get_flux(rxn_Alanina);
        flujo_acac = get_flux(rxn_Acetoacetato);
        flujo_bhb = get_flux(rxn_BetaHidroxi);
        flujo_pal = get_flux(rxn_Palmitato);
        flujo_urea = get_flux(rxn_Urea);
        
        % Buscar el flujo de ATP en las posibles candidatas
        flujo_atp = 0;
        
        for k = 1:length(rxn_ATP_candidatas)
            if ismember(rxn_ATP_candidatas{k}, model.rxns)
                flujo_atp = get_flux(rxn_ATP_candidatas{k});
                break;
            end
        end
        
        % --- CÁLCULO DEL RATIO GNG (Gluconeogénesis) ---
        flujo_precursores = abs(flujo_lac) + abs(flujo_ala);
        
        if flujo_precursores > 1e-4
            ratioGNG = flujo_glc / flujo_precursores;
        
        else
            ratioGNG = 0;
        
        end
        
        
        % --- CÁLCULO DEL RATIO CETO (Cetogénesis) ---
        flujo_cetonas = max(0, flujo_acac) + max(0, flujo_bhb);
        flujo_ag = abs(flujo_pal);
        
        if flujo_ag > 1e-4
            ratioCeto = flujo_cetonas / flujo_ag;
        
        else
            ratioCeto = 0;
        
        end
        
        estado = 'Nivel 5 Superado (Ratios Calculados)';
        
    else
            % Fallo termodinámico: El modelo no encontró una solución estable
            estado = 'Fallo Nivel 5: Inviable Termodinámicamente';
            ratioGNG = NaN;
            ratioCeto = NaN;
            flujo_urea= NaN;
            flujo_atp = NaN;
            estatus = 0;
    
    end
    
    
    % --- 5. ALMACENAMIENTO DE RESULTADOS ---
    
    Resultados.Estado{idx_res} = estado;
    Resultados.GNG_Ratio(idx_res) = ratioGNG;
    Resultados.CETO_Ratio(idx_res) = ratioCeto;
    Resultados.Urea(idx_res) = flujo_urea;
    Resultados.ATP(idx_res) = flujo_atp;

end