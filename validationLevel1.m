function [estatus, Resultados] = validationLevel1(model, idx_res, Resultados)
    arguments
        model
        idx_res = 1
        Resultados = struct();
    end
    
    
    % Inicializar estatus como exitoso por defecto
    
    estatus = 1;
    
    
    % --- DICCIONARIO DE REACCIONES CLAVE (Flujos de Entorno) ---
    
    rxn_Glucosa = 'EX_glc_D[e]';
    rxn_Lactato = 'EX_lac_L[e]';
    rxn_Alanina = 'EX_ala_L[e]';
    rxn_Palmitato = 'EX_hdca[e]';
    rxn_Acetoacetato = 'EX_acac[e]';
    rxn_BetaHidroxi = 'EX_bhb[e]';
    rxn_Urea = 'EX_urea[e]';
    rxn_Amonio = 'EX_nh4[e]';
    rxn_O2 = 'EX_o2[e]';
    rxn_CO2 = 'EX_co2[e]';
    rxn_ATP_candidatas = {'DM_atp[c]', 'ATPM', 'biomass_maintenance'};
    
    % --- DICCIONARIO DE SUBSISTEMAS DEPURADO (Fenotipo Basal Maduro) ---
    
    subsis = struct();
    
    % 1. Transporte Mitocondrial (Solo las esenciales verificadas)
    
    subsis(1).nombre = 'Trans_Mito';
    subsis(1).rxns = {'PYRt2m', 'ATPtm', 'C160CRNt'};
    subsis(1).alts = {{'AKGMALtm', 'ASPGLUm'}}; % Lanzadera Malato-Aspartato como alternativa flexible
    
    % 2. Metabolismo del Piruvato
    subsis(2).nombre = 'Metab_Piruvato';
    subsis(2).rxns = {'PDHm', 'PCm'};
    subsis(2).alts = {};
    
    % 3. Beta-Oxidación
    subsis(3).nombre = 'Beta_Oxidacion';
    subsis(3).rxns = {'C160CPT1', 'C160CPT2', 'ETF'};
    subsis(3).alts = {{'ETFQO'}};
    
    % 4. Ciclo de Krebs
    subsis(4).nombre = 'Ciclo_Krebs';
    subsis(4).rxns = {'CSm', 'ACONTm', 'ICDHxm', 'AKGDm', 'SUCOASm', 'SUCD1m', 'FUMm', 'MDHm'};
    subsis(4).alts = {};
    
    % 5. Cadena Respiratoria (OxPhos)
    subsis(5).nombre = 'Fosfo_Oxidativa';
    subsis(5).rxns = {'NADH2_u10minew', 'CYOR_u10minew', 'ATPS4minew'};
    subsis(5).alts = {{'CYOOm3inew', 'CYOOm2inew'}};
    
    % 6. Vías de Glúcidos Centrales (Glucólisis / Gluconeogénesis)
    subsis(6).nombre = 'Gluconeogenesis';
    subsis(6).rxns = {'ENO', 'PGM', 'PGK', 'GAPD', 'TPI', 'FBA', 'PGI', 'PEPCK', 'FBP', 'G6PPer'};
    subsis(6).alts = {{'PEPCKm'}};
    
    % --- EVALUACIÓN DE SUBSISTEMAS ---
    for s = 1:length(subsis)
        faltantes_criticas = {};
        
            for r = 1:length(subsis(s).rxns)
            
                if ~ismember(subsis(s).rxns{r}, model.rxns)
                    faltantes_criticas{end+1} = subsis(s).rxns{r};
                end
            
            end
        
        for a = 1:length(subsis(s).alts)
            grupo_alt = subsis(s).alts{a};
    
            if ~any(ismember(grupo_alt, model.rxns))
                faltantes_criticas{end+1} = ['(', strjoin(grupo_alt, ' o '), ')'];
            end
        
        end
        
        col_bool = subsis(s).nombre;
        col_miss = [subsis(s).nombre, '_Faltantes'];
        
        if isempty(faltantes_criticas)
            Resultados.(col_bool)(idx_res) = 1;
            Resultados.(col_miss){idx_res} = '';
        
        else
            Resultados.(col_bool)(idx_res) = 0;
            Resultados.(col_miss){idx_res} = strjoin(faltantes_criticas, ', ');
            estatus = 0;
        end
    
    end
    
    
    % --- EVALUACIÓN DE FOCO ROJO (Entorno básico) ---
    rxn_ATP = '';
    
    for k = 1:length(rxn_ATP_candidatas)
    
        if ismember(rxn_ATP_candidatas{k}, model.rxns)
    
            rxn_ATP = rxn_ATP_candidatas{k};
    
            break;
        
        end
    
    end
    
    
    faltantes_criticas = {};
    
    if ~ismember(rxn_Glucosa, model.rxns), faltantes_criticas{end+1} = rxn_Glucosa; end
    
    if ~ismember(rxn_Urea, model.rxns), faltantes_criticas{end+1} = rxn_Urea; end
    
    if ~ismember(rxn_O2, model.rxns), faltantes_criticas{end+1} = rxn_O2; end
    
    if ~ismember(rxn_Palmitato, model.rxns), faltantes_criticas{end+1} = rxn_Palmitato; end
    
    if ~ismember(rxn_Amonio, model.rxns), faltantes_criticas{end+1} = rxn_Amonio; end
    
    if ~ismember(rxn_CO2, model.rxns), faltantes_criticas{end+1} = rxn_CO2; end
    
    if isempty(rxn_ATP), faltantes_criticas{end+1} = 'Demanda de ATP'; end
    
    if ~(ismember(rxn_Lactato, model.rxns) || ismember(rxn_Alanina, model.rxns))
        faltantes_criticas{end+1} = ['(', rxn_Lactato, ' o ', rxn_Alanina, ')'];
    end
    
    
    if ~(ismember(rxn_Acetoacetato, model.rxns) || ismember(rxn_BetaHidroxi, model.rxns))
        faltantes_criticas{end+1} = ['(', rxn_Acetoacetato, ' o ', rxn_BetaHidroxi, ')'];
    end
    
    
    % Asignar resultados finales del nivel 1
    
    if isempty(faltantes_criticas)
        Resultados.Foco_Rojo(idx_res) = 1;
        Resultados.Foco_Rojo_Faltantes{idx_res} = '';
        Resultados.Estado{idx_res} = 'Nivel 1 Superado';
    
    else
        Resultados.Foco_Rojo(idx_res) = 0;
        Resultados.Foco_Rojo_Faltantes{idx_res} = strjoin(faltantes_criticas, ', ');
        Resultados.Estado{idx_res} = 'Fallo Foco Rojo';
        estatus = 0;
        fprintf(' -> FALLO ESTRUCTURAL. Faltan en entorno: %s.\n', strjoin(faltantes_criticas, ', '));
    end

end