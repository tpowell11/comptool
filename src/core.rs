use nalgebra::base::*;

/// Converts 3x3 matrices into voigt form
pub fn as_voigt(m: Matrix3<f32>) -> Matrix1x6<f32> {
    let mut out: Matrix1x6<f32> = Matrix1x6::zeros();
    out[0] = m[(0,0)];
    out[1] = m[(1,1)];
    out[2] = m[(2,2)];
    out[3] = m[(1,2)];
    out[4] = m[(0,2)];
    out[5] = m[(0,1)];
    
    return out;
}

/// Computes Lame's lambda modulus
pub fn lame_lambda(e: f32, nu: f32) -> f32 {
    return (nu*e)/((1.0+nu) * (1.0-2.0*nu))
}

/// Computes G or Lame's mu modulus from E and nu.
pub fn elastic_g(e: f32, nu: f32) -> f32 {
    return e/(2.0*(1.0+nu))
}

/// Computes the first invariant of an order 2 3x3 tensor
pub fn invar1(m: Matrix3<f32>) -> f32 {
    return m.trace()
}

/// Computes the second invariant of an order 2 3x3 tensor
pub fn invar2(m: Matrix3<f32>) -> f32 {
    return m[(1,1)]*m[(2,2)] + m[(2,2)]*m[(0,0)] + m[(0,0)]*m[(1,1)] - m[(0,2)].powi(2) - m[(1,2)].powi(2) - m[(0,1)].powi(2)
}

/// Computes the third invariant of an order 2 3x3 tensor
pub fn invar3(m: Matrix3<f32>) -> f32 {
    return m.determinant()
}


/// Computes all invariants for a order 2  3x3 tensor
pub fn invars(m: Matrix3<f32>) -> (f32, f32, f32) {
    return (
        invar1(m),
        invar2(m),
        invar3(m)
    )
}

/// Computes the isotropic stiffness matrix given the engineering moduli
pub fn c_isotropic(e: f32, nu: f32) -> Matrix6<f32> {
    let s11 = 1/e;
    let 
}