#include "define.h"

class STGraph {
    private:
        vector<int> V;  //顶点索引集合
        size_t nc;    //模糊区域数量
        vector<pair<int,int>> E;    //边集合
        DoubleMatrix capacity;   //容量矩阵
        DoubleMatrix flow;    //流量矩阵
        vector<int> parent;    //BFS路径

        //BFS
        double bfs(int s, int t);

    public:
        //构造
        STGraph(const DoubleMatrix& AngD, S& A, S& B, S& C);

        //最大流
        double maxFlow(int s, int t);

        //最小割
        pair<S,S> minCut();
};