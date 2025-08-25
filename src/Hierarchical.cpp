#include "../include/Hierarchical.h"
#include "../include/MeshPrepare.h"
#include "../include/STGraph.h"
#include "../include/Writer.h"

#include <queue>

//迭代层次分解
vector<S> Hierarchical::HierDecompose(const PolyMesh& mesh, const DoubleMatrix& Dist, const DoubleMatrix& AngD, bool binary, bool log) {

    queue<S> buffer;    //存储待分解的集合
    vector<S> result; //存储最终结果

    //初始化待分解集合
    vector<int> points = binary ? binInit(Dist) : kwayInit(Dist);
    auto Ss = Decompose(Dist, AngD, points);
    for (int i = 0; i < Ss.size(); i++) {
        buffer.push(Ss[i]);
    }

    if (log) {
        //清理文件路径
        system("del /Q/F ..\\output\\log\\*");
    }

    while (!buffer.empty()) {
        if (log) {
            static int i = 0;
            queue<S> log_buffer = buffer;
            vector<S> log_result = result;
            while (!log_buffer.empty()) {
                log_result.push_back(log_buffer.front());
                log_buffer.pop();
            }
            Writer::writePly(log_result, mesh, "../output/log/" + to_string(++i) + ".ply");
        }

        S next = buffer.front();
        buffer.pop();

        auto [sucess, nextDist, nextAngD, points] = getNext(Dist, AngD, next, binary);
        if (sucess) {
            result.push_back(next);
            continue;
        }
        
        auto Ss = Decompose(nextDist, nextAngD, points);
        for (int i = 0; i < Ss.size(); i++) {
            for (int j = 0; j < Ss[i].size(); j++) {
                Ss[i][j] = next[Ss[i][j]];
            }
            buffer.push(Ss[i]);
        }
    }
    return result;
}

//单次分解
vector<S> Hierarchical::Decompose(const DoubleMatrix& Dist, const DoubleMatrix& AngD, vector<int> points) {

    
    DoubleMatrix DoM = computeDoM(Dist, points);

    vector<vector<int>> count(Dist.size(), vector<int>(points.size(), 0));

    for (int ki = 0; ki < points.size(); ki++) {
        for (int kj = ki + 1; kj < points.size(); kj++) {
            S A, B, C;
            for (int i = 0; i < Dist.size(); i++) {
                double probi = DoM[i][ki] / (DoM[i][ki] + DoM[i][kj]);
                if (probi > 0.5 + EPSILON) {
                    A.push_back(i);
                }
                else if (probi < 0.5 - EPSILON) {
                    B.push_back(i);
                }
                else {
                    C.push_back(i);
                }
            }
            if (C.size() != 0) {
                STGraph stg(AngD, A, B, C);
                auto [CA, CB] = stg.minCut();
                A.insert(A.end(), CA.begin(), CA.end());
                B.insert(B.end(), CB.begin(), CB.end());
            }
            for (int i = 0; i < A.size(); i++) {
                count[A[i]][ki]++;
            }
            for (int i = 0; i < B.size(); i++) {
                count[B[i]][kj]++;
            }
        }
    }
    vector<S> Ss(points.size());

    for (int i = 0; i < count.size(); i++) {
        int max = 0;
        int max_k = -1;
        for (int k = 0; k < count[i].size(); k++) {
            if (count[i][k] > max) {
                max = count[i][k];
                max_k = k;
            }
        }
        Ss[max_k].push_back(i);
    }
    return Ss;
}


//初始化，返回2个初始点
vector<int> Hierarchical::binInit(const DoubleMatrix& Dist) {

    const size_t n = Dist.size();
    double max = 0.0;
    int a, b;

    for (int i = 0; i < n; i++) {
        for (int j = i + 1; j < n; j++) {
            if (Dist[i][j] > max && Dist[i][j] < INF) {
                max = Dist[i][j];
                a = i;
                b = j;
            }
        }
    }

    vector<int> points = { a,b };
    vector<int> last;
    do {
        last = points;
        DoubleMatrix DoM = computeDoM(Dist, points);
        for (int k = 0; k < 2; k++) {
            double min_sum = INF;
            for (int i = 0; i < n; i++) {
                double sum = 0.0;
                for (int j = 0; j < n; j++) {
                    if (Dist[i][j] < INF)
                    {
                        sum += DoM[j][k] * Dist[i][j];
                    }
                }
                if (sum < min_sum) {
                    min_sum = sum;
                    points[k] = i;
                }
            }
        }
        if (points[0] == points[1]) {
            points = last;
        }
    } while (last != points);

    return points;
}

//初始化，返回k个初始点
vector<int> Hierarchical::kwayInit(const DoubleMatrix& Dist) {
    vector<double> sum_dist(Dist.size());
    double min_sum = INF;
    int min_idx = -1;
    for (int i = 0; i < Dist.size(); i++) {
        for (int j = 0; j < Dist.size(); j++) {
            if (Dist[i][j] < INF) {
                sum_dist[i] += Dist[i][j];
            }
        }
        if (sum_dist[i] < min_sum) {
            min_sum = sum_dist[i];
            min_idx = i;
        }
    }
    vector<int> points = { min_idx };
    vector<double> g;
    for (int iter = 0; iter < MAX_ITER; iter++) {
        double max = 0.0;
        int max_idx = -1;
        for (int i = 0; i < Dist.size(); i++) {
            double min = INF;
            int min_idx = -1;
            for (auto& point : points) {
                if (Dist[point][i] < min) {
                    min = Dist[point][i];
                    min_idx = i;
                }
            }
            if (min > max) {
                max = min;
                max_idx = min_idx;
            }
        }

        double gk = INF;
        for (auto& point : points) {
            if (Dist[point][max_idx] < gk) {
                gk = Dist[point][max_idx];
            }
        }
        points.push_back(max_idx);
        g.push_back(gk);
    }
    
    double max_diff = 0.0;
    int max_diff_idx = -1;
    for (int i = 1; i < g.size(); i++) {
        double diff_g = g[i - 1] - g[i];
        if (diff_g > max_diff) {
            max_diff = diff_g;
            max_diff_idx = i;
        }
    }
    if (max_diff_idx < 1) {
       points.erase(points.begin() + 2, points.end());
    }
    else {
        points.erase(points.begin() + max_diff_idx + 1, points.end());
    }
    return  points;
}

//计算隶属度,返回（n，k）的隶属度矩阵
DoubleMatrix Hierarchical::computeDoM(const DoubleMatrix& Dist, const vector<int>& points) {
    const size_t n = Dist.size();

    DoubleMatrix DoMs;

    for (int i = 0; i < n; i++) {
        vector<double> DoM;
        double sum_prob = 0.0;
        for (int j = 0; j < points.size(); j++) {
            double prob = (i == points[j]) ? INF : (1.0 / Dist[i][points[j]]);
            sum_prob += prob;
            DoM.push_back(prob);
        }
        for (auto& prob : DoM) {
            if (prob == INF) {
                prob = 1.0;
            }
            else {
                prob /= sum_prob;
            }
        }
        DoMs.push_back(DoM);
    }

    return DoMs;
}

//计算初始点集的最大距离
double Hierarchical::max_pp_dist(const vector<int>& points, const DoubleMatrix& Dist) {
    double max = 0.0;
    for (int i = 0; i < points.size(); i++) {
        for (int j = i + 1; j < points.size(); j++) {
            if (Dist[points[i]][points[j]] > max && Dist[points[i]][points[j]] < INF) {
                max = Dist[points[i]][points[j]];
            }
        }
    }
    return max;
}

//终止条件判断
bool Hierarchical::isTerminated(double angle_diff, double dist_ratio, double max_pp_dist) {
    int score = 0;
    if (angle_diff < AA_MIN_DIST) {
        cout << "二面角之差条件满足：" << angle_diff << " < " << AA_MIN_DIST << endl;
        score++;   //角度差小于阈值，不分解
    }
    else {
        cout << "二面角之差条件不满足：" << angle_diff << " > " << AA_MIN_DIST << endl;
    }
    if (dist_ratio < MIN_RATIO) {
        cout << "平均距离比条件满足：" << dist_ratio << " < " << MIN_RATIO << endl;
        score++;   //平均距离小于阈值，不分解
    }
    else {
        cout << "平均距离比条件不满足：" << dist_ratio << " > " << MIN_RATIO << endl;
    }
    
    if (max_pp_dist < PP_MIN_DIST) {
        cout << "代表点距离条件满足：" << max_pp_dist << " < " << PP_MIN_DIST << endl;
        score++;
    }
    else {
        cout << "代表点距离条件不满足：" << max_pp_dist << " > " << PP_MIN_DIST << endl;
    }
    if (score >= 2) {
        cout << "满足分解条件" << endl;
        cout << endl;
        return true;
    }
    else
    {
        cout << "不满足分解条件" << endl;
        cout << endl;
        return false;
    }
}

//获得下一步参数
tuple<bool, DoubleMatrix, DoubleMatrix, vector<int>> Hierarchical::getNext(const DoubleMatrix& Dist, const DoubleMatrix& AngD, S next, bool binary) {
    size_t n = next.size();

    DoubleMatrix nextDist(n, vector<double>(n)), nextAngD(n, vector<double>(n));
    double max_angle = 0.0;
    double min_angle = INF;
    double sum_dist = 0.0;
    int sum_n = 0;

    for (int i = 0; i < n; i++) {
        nextDist[i][i] = 0.0;
        nextAngD[i][i] = 0.0;
        for (int j = i + 1; j < n; j++) {
            nextDist[i][j] = Dist[next[i]][next[j]];
            nextAngD[i][j] = AngD[next[i]][next[j]];
            nextDist[j][i] = nextDist[i][j];
            nextAngD[j][i] = nextAngD[i][j];
            if (nextAngD[i][j] > max_angle && nextAngD[i][j] < INF) {
                max_angle = nextAngD[i][j];
            }
            if (nextAngD[i][j] < min_angle) {
                min_angle = nextAngD[i][j];
            }
            if (Dist[next[i]][next[j]] < INF) {
                sum_dist += nextDist[i][j];
                sum_n++;
            }
        }
    }

    static double avg_Dist = -1;
    if (avg_Dist < 0) {
        //计算全局平均距离
        double sum_Dist = 0.0;
        double sum_N = 0;
        for (int i = 0; i < Dist.size(); i++) {
            for (int j = i + 1; j < Dist[i].size(); j++) {
                if (Dist[i][j] < INF) {
                    sum_Dist += Dist[i][j];
                    sum_N++;
                }
            }
        }
        avg_Dist = sum_Dist / sum_N;
    }
    

    vector<int> points = binary ? binInit(nextDist) : kwayInit(nextDist);
    return make_tuple(isTerminated(max_angle - min_angle, sum_dist / sum_n / avg_Dist, max_pp_dist(points, nextDist)),
                          nextDist, nextAngD, points);
}