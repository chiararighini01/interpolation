#include "Interpolation/grid_1d.hh"

SingleDiscretizationInfo::SingleDiscretizationInfo(std::vector<double> inter, std::vector<size_t> g_size,
                            std::function<double(double)> to_i_space,
                            std::function<double(double)> to_i_space_der,
                            std::function<double(double)> to_p_space,
                            std::function<double(double)> to_p_space_der)
{
   for (size_t pto=0; pto < inter.size(); pto++)
   {
        intervals_phys.emplace_back(inter[i], inter[i+1]) ; 
        intervals.emplace_back(to_i_space(inter[i]), to_i_space(inter[i+1]));
   } 
   grid_sizes= g_size;

   to_inter_space=to_i_space;
   to_inter_space_der=to_i_space_der;
   to_phys_space=to_p_space;
   to_phys_space_der= to_p_space_der;
}

Grid1D::Grid1D(const SingleDiscretizationInfo &d_info)
{
    _d_info=d_info;
    for (size_t i=0, i<_d_info.grid_sizes.size(), i++)
    {
        size_t grado= _d_info.grid_sizes[i];
        if(_stored_grids.find(grado) = _stored_grids.end()) //se non esiste ancora
        {
            _stored_grids[grado] = Chebyshev::StandardGrid(grado);
        }
    }
}
   /// The intepolating weights
   std::vector<std::function<double(double, const Chebyshev::StandardGrid &)>> _weights;
   /// Derivative of the interpolating weights (dw / du)
   std::vector<std::function<double(double, const Chebyshev::StandardGrid &)>> _weights_der;
   /// Weights minus 1 (w-1)
   std::vector<std::function<double(double, const Chebyshev::StandardGrid &)>> _weights_sub;
   /// Grid1D nodes in physical space
   std::vector<double> _coord;
   /// Grid1D nodes in interpolation space
   std::vector<double> _coord_inter;
   /// Conversion map from index in the weight array to index in the node array
   std::vector<i32> _from_iw_to_ic;
   /// Conversion map from index in the node array to indexes in the weight array
   std::vector<std::vector<i32>> _from_ic_to_iw;
   /// Conversion map from index in the weight array to sub-interval index (idx -> a)
   std::vector<size_t> _from_idx_to_inter;

   /// Weight derivative matrix
   std::vector<std::vector<double>> _der_matrix;
   /// Vector of indexes in the weight array corresponding to intervals boundaries (dim = num
   /// intervals + 1)
   std::vector<size_t> _delim_indexes;

   /// Vector of integrals of the weights
   vector_d _integral_weights;

   /// Number of weights
   size_t size = 0;
   /// Number of weights (as signed integer)
   i32 size_li = 0;
   /// Number of nodes
   size_t c_size = 0;
   /// Number of nodes (as signed integer)
   i32 c_size_li = 0;
