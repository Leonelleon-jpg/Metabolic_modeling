clear; clc;

% --- CONFIGURACIÓN DE DIRECTORIOS (Ajustado a tu estructura) ---
dataInputFolder = ['C:' filesep 'Users' filesep 'leole' filesep 'Documents' filesep 'Thesis_models'...
    filesep 'Transcripts_Thesis' filesep];
modelosFolder = fullfile(dataInputFolder, ['modelos' filesep 'Hipertenso']);
resultadosFolder = fullfile(dataInputFolder, 'resultados_validacion');

carpetasModelos = dir(modelosFolder);
carpetasModelos = carpetasModelos([carpetasModelos.isdir]);
carpetasModelos = carpetasModelos(~ismember({carpetasModelos.name}, {'.', '..'}));
numModelos = length(carpetasModelos);

fprintf('Extrayendo contenido estructural de %d modelos...\n', numModelos);

% 1. RECOPILAR TODAS LAS REACCIONES Y MODELOS
ReaccionesGlobales = {};
ModelosRxns = cell(numModelos, 1);
nombresModelos = cell(numModelos, 1);

for i = 1:numModelos
    nombrePaciente = carpetasModelos(i).name;
    archivosMat = dir(fullfile(modelosFolder, nombrePaciente, '*.mat'));
    if isempty(archivosMat), continue; end
    
    temp = load(fullfile(modelosFolder, nombrePaciente, archivosMat(3).name));
    campos = fieldnames(temp);
    model = temp.(campos{1});
    
    ModelosRxns{i} = model.rxns;
    nombresModelos{i} = strrep(nombrePaciente, '_', '\_'); % Escapar para gráficas
    ReaccionesGlobales = [ReaccionesGlobales; model.rxns];
end

% Universo de reacciones únicas en todos los modelos
ReaccionesGlobales = unique(ReaccionesGlobales);
numRxnsTotales = length(ReaccionesGlobales);

% 2. CONSTRUIR MATRIZ BINARIA DE PRESENCIA/AUSENCIA
MatrizBinaria = zeros(numModelos, numRxnsTotales);
for i = 1:numModelos
    MatrizBinaria(i, :) = ismember(ReaccionesGlobales, ModelosRxns{i})';
end

% 3. CÁLCULO DE DISIMILITUD (Distancia de Jaccard)
% pdist calcula la distancia por pares entre las filas (modelos)
dist_jaccard = pdist(MatrizBinaria, 'jaccard');
MatrizDistancias = squareform(dist_jaccard); % Convertir a matriz cuadrada

% =========================================================================
% --- VISUALIZACIONES ---
% =========================================================================

%% GRÁFICA 1: Dendrograma de Agrupamiento Jerárquico Estructural
figure('Name', 'Agrupamiento Jerárquico por Disimilitud Estructural', 'Color', 'w');
Z = linkage(dist_jaccard, 'ward'); 
% Ocultamos los nombres de los modelos en el eje Y para evitar superposición
[H, T, outperm] = dendrogram(Z, 0, 'Orientation', 'left');
set(H, 'LineWidth', 1.2);
title('Dendrograma de Similitud Estructural (N = 394)');
xlabel('Distancia de Jaccard');
ylabel('Modelos');
set(gca, 'YTickLabel', []); % Elimina el texto ilegible del eje Y
set(gca, 'FontSize', 10);

%% GRÁFICA 2: Heatmap de la Matriz de Distancias
figure('Name', 'Matriz de Disimilitud (Heatmap)', 'Color', 'w');
imagesc(MatrizDistancias(outperm, outperm)); 
colormap(flipud(hot)); 
colorbar;
title('Heatmap de Disimilitud de Jaccard (Ordenado por Dendrograma)');
% Eliminamos los ticks y etiquetas de ambos ejes, dejando solo los colores
set(gca, 'XTick', [], 'YTick', []); 
axis square;
set(gca, 'FontSize', 10);

%% GRÁFICA 3: Escalamiento Multidimensional (MDS / PCoA)
[Y, eigvals] = cmdscale(dist_jaccard);
figure('Name', 'PCoA - Espacio de Disimilitud Estructural', 'Color', 'w');
% Reducimos el tamaño del punto (30) y añadimos transparencia (0.6) 
% para que se note dónde se amontonan los modelos
scatter(Y(:,1), Y(:,2), 30, 'filled', ...
    'MarkerFaceColor', [0.2 0.6 0.8], ...
    'MarkerEdgeColor', 'none', ...
    'MarkerFaceAlpha', 0.6); 

title('Análisis de Coordenadas Principales (PCoA)');
xlabel(sprintf('Coordenada Principal 1 (%.1f%% varianza)', 100*eigvals(1)/sum(abs(eigvals))));
ylabel(sprintf('Coordenada Principal 2 (%.1f%% varianza)', 100*eigvals(2)/sum(abs(eigvals))));
grid on;

disp('Gráficas de disimilitud generadas con éxito.');