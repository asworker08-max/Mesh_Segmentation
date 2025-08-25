#include "../include/MeshPrepare.h"

#include <queue>
#include <OpenMesh/Core/IO/MeshIO.hh>

    //读取OFF文件，返回PolyMesh对象
PolyMesh MeshPrepare::MeshReader(const string& filename) {
    PolyMesh mesh;

    if (!OpenMesh::IO::read_mesh(mesh, filename)) {
        cerr << "无法读取文件，请检查文件路径" << endl;
        exit(1);
    }

    cout << "读取文件成功" << endl;
    cout << "顶点数：" << mesh.n_vertices() << endl;
    cout << "面数：" << mesh.n_faces() << endl;

    return mesh;
}

//计算mesh的所有相邻面的测地距离和角度距离
tuple<DoubleMatrix, DoubleMatrix, double, double> MeshPrepare::get_ff_Dist(PolyMesh& mesh) {

    const size_t n = mesh.n_faces(); //面数

    //用于计算平均值
    int sum_n = 0;
    double sum_GeoD = 0.0;
    double sum_AngD = 0.0;

    vector<PolyMesh::Point> centroids;    //存储每个面的质心
    vector<PolyMesh::Normal> normals;    //存储每个面的法向量

    //存储测地距离和角度距离
    DoubleMatrix GeoD(n, vector<double>(n, INF));
    DoubleMatrix AngD(n, vector<double>(n, INF));

    //计算每个面的质心和法向量
    for (const auto& fhi : mesh.faces()) {
        centroids.push_back(mesh.calc_face_centroid(fhi));
        normals.push_back(mesh.calc_face_normal(fhi));
    }

    for (auto fhi : mesh.faces()) {
        GeoD[fhi.idx()][fhi.idx()] = 0.0;
        AngD[fhi.idx()][fhi.idx()] = 0.0;

        for (auto fhj : mesh.ff_range(fhi)) {
            double GeoDij = (centroids[fhi.idx()] - centroids[fhj.idx()]).norm();

            double cos_angle = normals[fhi.idx()] | normals[fhj.idx()];
            cos_angle = max(-1.0, min(1.0, cos_angle));
            double eta = cos_angle > 0 ? 0.2 : 1;
            double AngDij = eta * (1 - cos_angle);

            sum_n++;
            sum_GeoD += GeoDij;
            sum_AngD += AngDij;

            GeoD[fhi.idx()][fhj.idx()] = GeoDij;
            AngD[fhi.idx()][fhj.idx()] = AngDij;
        }
    }

    return make_tuple(GeoD, AngD, sum_GeoD / sum_n, sum_AngD / sum_n);
}

//求mesh的对偶图
DoubleMatrix MeshPrepare::getDualGraph(const PolyMesh& mesh,const DoubleMatrix& GeoD, const DoubleMatrix& AngD, const double& avg_GeoD, const double& avg_AngD) {
    const size_t n = mesh.n_faces(); //面数
    DoubleMatrix Graph(n, vector<double>(n, INF));

    for (auto fhi : mesh.faces()) {
        Graph[fhi.idx()][fhi.idx()] = 0.0;
        for (auto fhj : mesh.ff_range(fhi)) {
            double GeoDij = GeoD[fhi.idx()][fhj.idx()];
            if (GeoDij == INF) {
                continue;
            }
            double AngDij = AngD[fhi.idx()][fhj.idx()];
            Graph[fhi.idx()][fhj.idx()] = DELTA * GeoDij / avg_GeoD + (1 - DELTA) * AngDij / avg_AngD;
        }
    }
    return Graph;
}

//重复Dijstra算法，计算所有顶点对之间的最短路径，返回距离矩阵
DoubleMatrix MeshPrepare::getDist(const DoubleMatrix& graph) {
    const size_t n = graph.size();
    vector<vector<double>> dist(n, vector<double>(n, INF));
    //根据graph构建邻接表
    vector<vector<pair<double, int>>> adj(n);
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            if (graph[i][j] != INF) {
                adj[i].push_back({ graph[i][j], j });
            }
        }
    }

    for (int src = 0; src < n; src++) {
        //单源Dijstra算法
        dist[src][src] = 0.0;

        priority_queue<pair<double, int>, vector<pair<double, int>>, greater<pair<double, int>>> pq;
        pq.push({ 0.0, src });

        while (!pq.empty()) {
            auto [current_dist, u] = pq.top();
            pq.pop();

            if (current_dist > dist[src][u]) {
                continue;
            }

            for (auto& [weight, v] : adj[u]) {
                if (u == v) continue;

                double new_dist = dist[src][u] + weight;
                if (new_dist < dist[src][v]) {
                    dist[src][v] = new_dist;
                    pq.push({ new_dist, v });
                }
            }
        }
        //进度条
        if ((src + 1) % 100 == 0 || (src + 1) == n) {
            cout << "\r" << "Dijstra计算中: " << (src + 1) * 100 / n << "%";
            if ((src + 1) == n) {
                cout << endl;
            }
        };
    }
    return dist;
}