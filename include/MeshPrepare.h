#include "define.h"

class MeshPrepare {

public:
    //读取OFF文件，返回PolyMesh对象
    static PolyMesh MeshReader(const string& filename);
    //计算mesh的所有相邻面的测地距离和角度距离
    static tuple<DoubleMatrix, DoubleMatrix,  double, double> get_ff_Dist(PolyMesh& mesh);
    //求mesh的对偶图
    static DoubleMatrix getDualGraph(const PolyMesh& mesh, const DoubleMatrix& GeoD, const DoubleMatrix& AngD, const double& avg_GeoD, const double& avg_AngD);
    //计算所有顶点对之间的最短路径，返回距离矩阵
    static DoubleMatrix getDist(const DoubleMatrix& graph);

};