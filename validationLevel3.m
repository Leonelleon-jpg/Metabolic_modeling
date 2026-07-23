function [estatus, Resultados] = validationLevel3(model, idx_res, Resultados)
    arguments
        model
        idx_res = 1
        Resultados = struct() % Recibe los resultados de los niveles anteriores
    end
    
    estatus = 1;
    umbral_flujo = 1e-4; % Tolerancia para considerar que el flujo existe
    
    % Desactivar advertencias de COBRA para no saturar la consola
    warning('off', 'all');
    
    % =====================================================================
    % 1. PRUEBA DE GLUCONEOGÉNESIS (Exportación de Glucosa)
    % =====================================================================
    model_gng = changeObjective(model, 'EX_glc_D[e]');
    sol_gng = optimizeCbModel(model_gng, 'max');
    
    if sol_gng.stat == 1 && sol_gng.obj > umbral_flujo
        Resultados.Produce_Glucosa(idx_res) = 1;
        Resultados.FlujoMax_GNG(idx_res) = sol_gng.obj;
    else
        Resultados.Produce_Glucosa(idx_res) = 0;
        Resultados.FlujoMax_GNG(idx_res) = 0;
        estatus = 0;
        fprintf('  -> FALLO TAREA: El modelo no puede exportar Glucosa.\n');
    end
    
    % =====================================================================
    % 2. PRUEBA DE UREOGÉNESIS (Exportación de Urea)
    % =====================================================================
    model_urea = changeObjective(model, 'EX_urea[e]');
    sol_urea = optimizeCbModel(model_urea, 'max');
    
    if sol_urea.stat == 1 && sol_urea.obj > umbral_flujo
        Resultados.Produce_Urea(idx_res) = 1;
        Resultados.FlujoMax_Urea(idx_res) = sol_urea.obj;
    else
        Resultados.Produce_Urea(idx_res) = 0;
        Resultados.FlujoMax_Urea(idx_res) = 0;
        estatus = 0;
        fprintf('  -> FALLO TAREA: El modelo no puede exportar Urea.\n');
    end
    
    % =====================================================================
    % 3. PRUEBA DE CETOGÉNESIS (Exportación de Cuerpos Cetónicos)
    % =====================================================================
    % El hígado exporta principalmente Acetoacetato y Beta-hidroxibutirato.
    % Probamos maximizar Acetoacetato primero.
    model_ceto = changeObjective(model, 'EX_acac[e]');
    sol_ceto = optimizeCbModel(model_ceto, 'max');
    
    % Si acetoacetato falla, probamos con Beta-hidroxibutirato como respaldo
    if sol_ceto.stat ~= 1 || sol_ceto.obj <= umbral_flujo
        model_ceto = changeObjective(model, 'EX_bhb[e]');
        sol_ceto = optimizeCbModel(model_ceto, 'max');
    end
    
    if sol_ceto.stat == 1 && sol_ceto.obj > umbral_flujo
        Resultados.Produce_Cetonas(idx_res) = 1;
        Resultados.FlujoMax_Ceto(idx_res) = sol_ceto.obj;
    else
        Resultados.Produce_Cetonas(idx_res) = 0;
        Resultados.FlujoMax_Ceto(idx_res) = 0;
        estatus = 0;
        fprintf('  -> FALLO TAREA: El modelo no puede exportar Cuerpos Cetónicos.\n');
    end
    
    % Reactivar advertencias
    warning('on', 'all');
    
    % =====================================================================
    % 4. VEREDICTO DEL NIVEL 3
    % =====================================================================
    if estatus == 1
        Resultados.Estado{idx_res} = 'Nivel 3 Superado (Exporta metabolitos clave)';
    else
        Resultados.Estado{idx_res} = 'Fallo Nivel 3: Pérdida de función hepática';
    end
end