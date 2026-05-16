close all
clear all

%% 路径设置及STL模型名称设置 
file_path = 'C:\Users\rcb91\Desktop\test\3'; %文件路径
aneu_model = 1;                      %动脉瘤类型，1表示侧壁动脉瘤，2表示分叉动脉瘤

aneuName = 'aneu.stl';  %动脉瘤壁stl文件名
neckName = 'neck.stl';  %动脉瘤颈平面stl文件名
centerlineName = {'1.txt','2.txt','3.txt'};  %mimics导出中心线txt文件名


%% STL模型和mimics中心线数据读取
% STL模型数据读取
if ~exist([file_path,'\',aneuName],'file')
    error([aneuName,'不存在']);
else
    data_aneu = stlread([file_path,'\',aneuName]);
end
if ~exist([file_path,'\',neckName],'file')
    error([neckName,'不存在']);
else
    data_neck = stlread([file_path,'\',neckName]);
end

faces_aneu = data_aneu.faces;
vertices_aneu = data_aneu.vertices;
faces_neck = data_neck.faces;
vertices_neck = data_neck.vertices;
[unique_face_aneu, unique_vertices_aneu] = uniqueSTL(faces_aneu,vertices_aneu);
[unique_face_neck, unique_vertices_neck] = uniqueSTL(faces_neck,vertices_neck);
faces_aneu_closed = [faces_aneu;faces_neck+faces_aneu(end,end)];
vertices_aneu_closed = [vertices_aneu;vertices_neck];


% mimics中心线数据读取
if aneu_model == 1
    centerline_num = 1;
else
    if aneu_model == 2
        centerline_num = length(centerlineName);
    else
        error('aneu_model输入错误');
    end
end

for i = 1:centerline_num
    if ~exist([file_path,'\',centerlineName{i}],'file')
        error([centerlineName{i},'不存在']);
    else
        centerline{i} = centerlineRead([file_path,'\',centerlineName{i}]);
    end
    Dh_position = find(strcmp(centerline{i}.paramNames, 'Dh'));
    if isempty(Dh_position)
        error([centerlineName{i},'中未找到中心线截面的水力直径']);
    end
    Dh_index(i) = Dh_position;
end

%% 瘤颈质心和边缘
% 初始化质心和总面积
centroid = [0, 0, 0];
totalArea = 0;

% 遍历每个三角形面片，计算其质心和面积
for i = 1:size(faces_neck, 1)
    % 获取当前三角形的顶点索引
    face = faces_neck(i, :);
    
    % 获取当前三角形的顶点坐标
    v1 = vertices_neck(face(1), :);
    v2 = vertices_neck(face(2), :);
    v3 = vertices_neck(face(3), :);
    
    % 计算三角形的质心
    triangleCentroid = (v1 + v2 + v3) / 3;
    
    % 计算三角形的面积
    Area = triangleArea(v1,v2,v3);
    
    % 累加质心坐标和面积
    centroid = centroid + triangleCentroid * Area;
    totalArea = totalArea + Area;
end

% 计算平面的质心坐标
centroid = centroid / totalArea;


% 找到平面的边缘点
edges = [unique_face_neck(:, [1, 2]); unique_face_neck(:, [2, 3]); unique_face_neck(:, [3, 1])];
edges = sort(edges, 2); % 对每一行的两个点进行排序，使得每条边的两个点有序
[uniqueEdges, ~, ic] = unique(edges, 'rows');
edgeCounts = histcounts(ic, length(uniqueEdges));

% 边缘是只出现一次的edge
boundaryEdges = uniqueEdges(edgeCounts == 1, :);

% 计算周长
perimeter_neck = 0;
for i = 1:size(boundaryEdges, 1)
    % 获取边的两个顶点坐标
    v1 = unique_vertices_neck(boundaryEdges(i, 1), :);
    v2 = unique_vertices_neck(boundaryEdges(i, 2), :);
    
    % 计算边的长度并累加
    edgeLength = norm(v2 - v1);
    perimeter_neck = perimeter_neck + edgeLength;
end

% 可视化原始 STL 模型和边缘
figure(1);
hold on;

% 可视化原始 STL 模型
trisurf(unique_face_neck, unique_vertices_neck(:,1), unique_vertices_neck(:,2), unique_vertices_neck(:,3), 'FaceColor', 'cyan', 'FaceAlpha', 0.8, 'EdgeColor', 'none');

% 可视化质心
plot3(centroid(1), centroid(2), centroid(3), 'b*', 'MarkerSize', 10, 'LineWidth', 2);

% 可视化边缘
for i = 1:size(boundaryEdges, 1)
    v1 = unique_vertices_neck(boundaryEdges(i, 1), :);
    v2 = unique_vertices_neck(boundaryEdges(i, 2), :);
    plot3([v1(1), v2(1)], [v1(2), v2(2)], [v1(3), v2(3)], 'r-', 'LineWidth', 2);
end

% 设置图形属性
axis equal;
title('瘤颈面质心和边缘');
xlabel('X');
ylabel('Y');
zlabel('Z');
legend('瘤颈面', '质心', '边缘');
view([-135 35]);
hold off;



%% 瘤颈面法向量
for i = 1:size(faces_neck,1)
    triangle_normal(i,:) = nv(vertices_neck(faces_neck(i,1),:),vertices_neck(faces_neck(i,2),:),vertices_neck(faces_neck(i,3),:));
end
triangle_normal = round(triangle_normal,4);

% 将法向量矩阵中的每一行转化为字符串（为了方便比较）
vectorStrings = arrayfun(@(row) mat2str(triangle_normal(row, :)), (1:size(triangle_normal, 1))', 'UniformOutput', false);

% 统计每个法向量的出现次数
[uniqueVectors, ~, idx] = unique(vectorStrings);
vectorCounts = histc(idx, 1:numel(uniqueVectors));

% 找到出现次数最多的法向量
[~, maxIdx] = max(vectorCounts);
neck_normal = eval(uniqueVectors{maxIdx});


%% 垂直高度(H)
for i = 1:size(unique_vertices_aneu,1)
    H_total(i) = abs(dot(neck_normal, unique_vertices_aneu(i,:) - centroid)) / norm(neck_normal);
end
[aneu_H,aneu_H_index] = max(H_total);
point_H_aneu = unique_vertices_aneu(aneu_H_index,:);
if dot(neck_normal, point_H_aneu - centroid) < 0  
    neck_normal = -neck_normal;
else
    faces_aneu_closed = [faces_aneu;faces_neck(:,[2,1,3])+faces_aneu(end,end)];
end
distance_H = H_total(aneu_H_index);
point_H_neck = point_H_aneu - distance_H .* neck_normal;


%% 最大高度（Hmax）
for i = 1:size(unique_vertices_aneu,1)
    Hmax_total(i) = distance(unique_vertices_aneu(i,:),centroid);
end
[aneu_Hmax,aneu_Hmax_index] = max(Hmax_total);
point_Hmax = unique_vertices_aneu(aneu_Hmax_index,:);


%% 中部直径
Area_max = 0;
for n = 0:100
    planePoint = point_H_aneu - 1/100 * n * distance_H .* neck_normal; % 切面上的一点
    
    % 计算三角面片与切面的交线
    intersected_edges = [];
    for i = 1:size(unique_face_aneu, 1)
        % 获取三角面片的顶点
        v1 = unique_vertices_aneu(unique_face_aneu(i, 1), :);
        v2 = unique_vertices_aneu(unique_face_aneu(i, 2), :);
        v3 = unique_vertices_aneu(unique_face_aneu(i, 3), :);
        
        % 计算每条边与切面的交点
        [intersect1, is_intersect1] = intersectEdgePlane(v1, v2, neck_normal, planePoint);
        [intersect2, is_intersect2] = intersectEdgePlane(v2, v3, neck_normal, planePoint);
        [intersect3, is_intersect3] = intersectEdgePlane(v3, v1, neck_normal, planePoint);
        
        % 如果有交点，记录交线的端点
        if is_intersect1 && is_intersect2
            intersected_edges = [intersected_edges; intersect1, intersect2];
        end
        if is_intersect2 && is_intersect3
            intersected_edges = [intersected_edges; intersect2, intersect3];
        end
        if is_intersect3 && is_intersect1
            intersected_edges = [intersected_edges; intersect3, intersect1];
        end
    end
    
    Area = 0;
    for i = 1:size(intersected_edges,1)
        Area = Area + triangleArea(intersected_edges(i,1:3),intersected_edges(i,4:6),planePoint);
    end

    if Area > Area_max
        Area_max = Area;
        surfaceArea_middle = Area_max;
        intersected_edges_middle = intersected_edges;
        perimeter_middle = 0;
        for i = 1:size(intersected_edges_middle,1)
            perimeter_middle = perimeter_middle + distance(intersected_edges_middle(i,1:3),intersected_edges_middle(i,4:6));
        end
        n_middle = n;
    end
end

D_middle = 4*surfaceArea_middle/perimeter_middle;

%% 载瘤动脉直径（Dv）
for i = 1:length(centerline)
    if distance(centerline{i}.data(1,1:3),centroid) > distance(centerline{i}.data(end,1:3),centroid)
        centerline{i}.data = flip(centerline{i}.data,1); %如果第一行不是近端点，则矩阵倒序
    end
    if distance(centerline{i}.data(1,1:3),centroid) == distance(centerline{i}.data(end,1:3),centroid)
        error('中心线远近端点识别错误');
    end
    D1(i) = centerline{i}.data(1,Dh_index(i));
    slice_distance(i) = 1.5*D1(i);
end

for i = 1:length(centerline)
    centerline_distance = 0;
    for j = 1:size(centerline{i}.data,1)-1
        centerline_distance = centerline_distance + distance(centerline{i}.data(j,1:3),centerline{i}.data(j+1,1:3));
        if slice_distance(i) - centerline_distance < 0
            D2_index(i) = j;
            D2(i) = centerline{i}.data(j,Dh_index(i));
            break;
        end
    end
end

Dv = sum((D1+D2)/2)/length(centerline);

%% 观察平面法向量
if aneu_model == 1
    flow_vector = centerline{1}.data(1,1:3) - centerline{1}.data(D2_index(1),1:3);
    view_normal = cross(flow_vector,neck_normal);
    view_normal = view_normal / norm(view_normal);
    view_neck_vector = cross(view_normal,neck_normal);
    if dot(flow_vector,view_neck_vector) < 0
        view_neck_vector = -view_neck_vector;
    end
end

%% 倾角、入流角、血管角
if aneu_model == 1
    view_Hmax_vector = (point_Hmax-centroid) - dot(point_Hmax-centroid,view_normal) / norm(view_normal) * view_normal;
    thA = dot(view_neck_vector,view_Hmax_vector)/norm(view_neck_vector)/norm(view_Hmax_vector);
    thA = 180-rad2deg(acos(thA));
    
    thF = dot(flow_vector,view_Hmax_vector)/norm(flow_vector)/norm(view_Hmax_vector);
    thF = 180-rad2deg(acos(thF));
    
    thV = dot(flow_vector,view_neck_vector)/norm(flow_vector)/norm(view_neck_vector);
    if dot(flow_vector,neck_normal) > 0
        thV = rad2deg(acos(thV));
    else
        thV = -rad2deg(acos(thV));
    end
end

%% 表面积和体积
surfaceArea_aneu = surfaceAreaSTL(faces_aneu,vertices_aneu);
surfaceArea_neck = surfaceAreaSTL(faces_neck,vertices_neck);
volume_aneu = volumeSTL(faces_aneu_closed,vertices_aneu_closed);

%% 动脉瘤凸包
vertices_convhull = vertices_aneu_closed;
[faces_convhull, volume_convhull] = convhull(vertices_convhull);
surfaceArea_convhull = surfaceAreaSTL(faces_convhull,vertices_convhull) - surfaceArea_neck;

% 可视化原始 STL 模型和凸包
figure(2);
trisurf(faces_aneu, vertices_aneu(:,1), vertices_aneu(:,2), vertices_aneu(:,3), 'FaceColor', 'yellow', 'FaceAlpha', 0.5, 'EdgeColor', 'none');
hold on;
trisurf(faces_convhull, vertices_convhull(:,1), vertices_convhull(:,2), vertices_convhull(:,3), 'FaceColor', 'blue', 'FaceAlpha', 0.2, 'EdgeColor', 'none');
axis equal;
title('动脉瘤模型和凸包');
xlabel('X');
ylabel('Y');
zlabel('Z');
legend('动脉瘤', '凸包');
view([-135 35]);
hold off;

%% 动脉瘤多点可视化
% 可视化H点和Hmax点
figure(3);
trisurf(unique_face_aneu, unique_vertices_aneu(:,1), unique_vertices_aneu(:,2), unique_vertices_aneu(:,3), 'FaceColor', 'yellow', 'FaceAlpha', 0.5, 'EdgeColor', 'none');
hold on;
plot3(unique_vertices_aneu(aneu_H_index,1), unique_vertices_aneu(aneu_H_index,2), unique_vertices_aneu(aneu_H_index,3), 'r*', 'MarkerSize', 5, 'LineWidth', 2);
plot3(unique_vertices_aneu(aneu_Hmax_index,1), unique_vertices_aneu(aneu_Hmax_index,2), unique_vertices_aneu(aneu_Hmax_index,3), 'c*', 'MarkerSize', 5, 'LineWidth', 2);
plot3(centroid(1), centroid(2), centroid(3), 'b*', 'MarkerSize', 10, 'LineWidth', 2);
plot3(point_H_neck(1), point_H_neck(2), point_H_neck(3), 'r*', 'MarkerSize', 10, 'LineWidth', 2);

% 可视化边缘
for i = 1:size(intersected_edges_middle, 1)
    v1 = intersected_edges_middle(i,1:3);
    v2 = intersected_edges_middle(i,4:6);
    plot3([v1(1), v2(1)], [v1(2), v2(2)], [v1(3), v2(3)], 'r-', 'LineWidth', 2);
end

axis equal;
title('动脉瘤多点可视化');
xlabel('X');
ylabel('Y');
zlabel('Z');
legend('动脉瘤', 'H点','Hmax点','质心','垂直点','中部切面');
view([-135 35]);
hold off;

%% 剩余形态参数计算
% 颈部直径（Dneck）
D_neck = 4*surfaceArea_neck/perimeter_neck;

% AR、SR、BNR
AR = aneu_H / D_neck;
SR = aneu_Hmax / Dv;
BNR = D_middle / D_neck;

% 三个指数
UI = 1 - (volume_aneu / volume_convhull);
EI = 1 - (18*pi)^(1/3) * volume_convhull^(2/3) / surfaceArea_convhull;
NSI = 1 - (18*pi)^(1/3) * volume_aneu^(2/3) / surfaceArea_aneu;

%% 参数汇总
all_parameters{1,1} = "垂直高度H";all_parameters{2,1} = aneu_H;
all_parameters{1,end+1} = "最大高度Hmax";all_parameters{2,end} = aneu_Hmax;
all_parameters{1,end+1} = "中部直径Dmiddle";all_parameters{2,end} = D_middle;
all_parameters{1,end+1} = "颈部直径Dneck";all_parameters{2,end} = D_neck;
all_parameters{1,end+1} = "载瘤动脉直径Dv";all_parameters{2,end} = Dv;
all_parameters{1,end+1} = "AR";all_parameters{2,end} = AR;
all_parameters{1,end+1} = "SR";all_parameters{2,end} = SR;
all_parameters{1,end+1} = "BNR";all_parameters{2,end} = BNR;
all_parameters{1,end+1} = "动脉瘤体积";all_parameters{2,end} = volume_aneu;
all_parameters{1,end+1} = "动脉瘤表面积";all_parameters{2,end} = surfaceArea_aneu;
all_parameters{1,end+1} = "UI";all_parameters{2,end} = UI;
all_parameters{1,end+1} = "EI";all_parameters{2,end} = EI;
all_parameters{1,end+1} = "NSI";all_parameters{2,end} = NSI;
if aneu_model == 1
    all_parameters{1,end+1} = "倾角θA";all_parameters{2,end} = thA;
    all_parameters{1,end+1} = "入流角θF";all_parameters{2,end} = thF;
    all_parameters{1,end+1} = "血管角θV";all_parameters{2,end} = thV;
end


%% Function
% 读取mimics导出的单挑中心线txt数据
function Struct_data = centerlineRead(mimics_centerline_txt)
fileContent = fileread(mimics_centerline_txt);

% 分割文件内容为行
fileLines = strsplit(fileContent, '\n');

% 初始化变量
paramLineIdx = 0;
paramNames = [];

% 找到包含参数名的行
for i = 1:length(fileLines)
    if contains(fileLines{i}, 'Px') && contains(fileLines{i}, 'Py') && contains(fileLines{i}, 'Pz') && contains(fileLines{i}, 'Tx') && contains(fileLines{i}, 'Ty') && contains(fileLines{i}, 'Tz')
        paramLineIdx = i;
        paramNames = strsplit(strtrim(fileLines{i}));
        break;
    end
end

% 检查是否找到参数名行
if paramLineIdx == 0
    error('未找到参数名行');
end

% 提取数据行
dataLines = fileLines(paramLineIdx + 1:end);

% 解析数据行并生成矩阵
for i = 1:length(dataLines)
    element = strsplit(strtrim(dataLines{i}));
    if isempty(element{1})
        break;
    else
        datacell{i} = element;
    end
end

dataMatrix = [];
for i = 1:length(datacell)
    for j = 1:length(paramNames)
        if strcmp(datacell{i}{j}, 'n/a')
            dataMatrix(i, j) = NaN;
        else
            dataMatrix(i, j) = str2double(datacell{i}{j});
        end
    end
end

Struct_data = struct('paramNames', {paramNames}, 'data', dataMatrix);
end

% 将stlread读取的face和vertices转化为不重复的vertices
function [unique_face, unique_vertices] = uniqueSTL(faces,vertices)
[unique_vertices, ~, uniqueIdx] = unique(vertices, 'rows', 'stable');
unique_face = faces;
for i = 1:size(unique_vertices,1)
    row = find(uniqueIdx==i);
    logicalIndex = ismember(faces, row);
    unique_face(logicalIndex) = i;
end
end

% STL表面积计算
function surfaceArea = surfaceAreaSTL(faces,vertices)
surfaceArea = 0;
% 遍历每个三角形面片，计算面积并累加
for i = 1:size(faces, 1)
    % 获取当前三角形的顶点索引
    face = faces(i, :);
    
    % 获取当前三角形的顶点坐标
    v1 = vertices(face(1), :);
    v2 = vertices(face(2), :);
    v3 = vertices(face(3), :);
    
    % 计算三角形面的面积
    Area = triangleArea(v1,v2,v3);
    
    % 累加面积
    surfaceArea = surfaceArea + Area;
end
end

% 空间3点计算三角形面积
function Area = triangleArea(v1,v2,v3)
    edge1 = v2 - v1;
    edge2 = v3 - v1;
    Area = norm(cross(edge1, edge2)) / 2;
end

% STL体积计算
function volume = volumeSTL(faces,vertices)
volume = 0;
% 计算每个三角形的体积并累加
for i = 1:size(faces, 1)
    % 获取当前三角形的顶点索引
    face = faces(i, :);
    
    % 获取当前三角形的顶点坐标
    v1 = vertices(face(1), :);
    v2 = vertices(face(2), :);
    v3 = vertices(face(3), :);
    
    % 计算体积
    tetraVolume = dot(v1, cross(v2, v3)) / 6;
    
    % 累加体积
    volume = volume + tetraVolume;
end

% 取绝对值（保证体积为正）
volume = abs(volume);
end

% 三点法向量函数
function normal_vector = nv(v1,v2,v3)

edge1 = v2 - v1;
edge2 = v3 - v1;

normal_vector = cross(edge1,edge2);
normal_vector = normal_vector / norm(normal_vector);
end

% 空间两点之间距离函数
function distance = distance(p1,p2)
distance = sqrt((p1(1)-p2(1))^2+(p1(2)-p2(2))^2+(p1(3)-p2(3))^2);
end

% 计算边与切面的交点
function [intersect_point, is_intersect] = intersectEdgePlane(v1, v2, normal, point_on_plane)
% 计算边的向量
edge_vector = v2 - v1;
% 计算点到切面的向量
point_vector = point_on_plane - v1;
% 计算点到切面的投影
dot_product = dot(point_vector, normal);
projection_length = dot(edge_vector, normal);

if abs(projection_length) < 1e-6
    % 平行或共面
    is_intersect = false;
    intersect_point = [];
    return;
end

% 计算交点位置
t = dot_product / projection_length;
if t < 0 || t > 1
    % 交点不在边上
    is_intersect = false;
    intersect_point = [];
else
    % 计算交点坐标
    intersect_point = v1 + t * edge_vector;
    is_intersect = true;
end
end
