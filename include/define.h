#define _USE_MATH_DEFINES
#include <limits>
#include <vector>
#include <OpenMesh/Core/Mesh/PolyMesh_ArrayKernelT.hh>

using namespace std;

using DoubleMatrix = vector<vector<double>>;
using S = vector<int>;

typedef OpenMesh::PolyMesh_ArrayKernelT<> PolyMesh;

#define INF  (numeric_limits<double>::infinity())

//参数设定
#define EPSILON  0.01	//影响模糊区域大小
#define DELTA  0.8		//影响测地距离与角度距离的权重
#define PP_MIN_DIST  10.0	//代表点距离最小阈值
#define AA_MIN_DIST  1.0	//角度距离最小阈值
#define MIN_RATIO  0.6		//patch平均距离与全局平均距离的比值最小阈值
#define MAX_ITER  20		//k-way分割中选取代表点的最大迭代次数