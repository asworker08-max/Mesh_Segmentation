#include "define.h"


class Hierarchical {
public:
	//层次分解
	static vector<S> HierDecompose(const PolyMesh& mesh, const DoubleMatrix& Dist, const DoubleMatrix& AngD, bool binary = true, bool log = false);
	//单次分解
	static vector<S> Decompose(const DoubleMatrix& Dist, const DoubleMatrix& AngD, vector<int> points);

private:
	//两路初始化
	static vector<int> binInit(const DoubleMatrix& Dist);
	//k路初始化
	static vector<int> kwayInit(const DoubleMatrix& Dist);
	//计算隶属度
	static DoubleMatrix computeDoM(const DoubleMatrix& Dist, const vector<int>& points);
	//计算初始点集最大距离
	static double max_pp_dist(const vector<int>& points, const DoubleMatrix& Dist);
	//终止条件判断
	static bool isTerminated(double angle_diff, double dist_ratio, double max_pp_dist);
	//获得下一步参数
	static tuple<bool, DoubleMatrix, DoubleMatrix, vector<int>> getNext(const DoubleMatrix& Dist, const DoubleMatrix& AngD, S next, bool binary);
};