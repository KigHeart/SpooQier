//! Dependency-free numerical core for SpooQier.
//! Consumes orthonormal eigenspace frames from an upstream Hamiltonian solver.
//! Computes determinant-line U(1) link phases, loop holonomy and plaquette phase.
//! It does not invent band structures or claim material topological invariants.

use core::fmt;

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Complex64 { pub re: f64, pub im: f64 }

impl Complex64 {
    pub const fn new(re: f64, im: f64) -> Self { Self { re, im } }
    pub fn conj(self) -> Self { Self::new(self.re, -self.im) }
    pub fn norm(self) -> f64 { self.re.hypot(self.im) }
    pub fn scale(self, x: f64) -> Self { Self::new(self.re*x, self.im*x) }
    fn add(self, z: Self) -> Self { Self::new(self.re+z.re, self.im+z.im) }
    fn sub(self, z: Self) -> Self { Self::new(self.re-z.re, self.im-z.im) }
    fn mul(self, z: Self) -> Self { Self::new(self.re*z.re-self.im*z.im, self.re*z.im+self.im*z.re) }
    fn div(self, z: Self) -> Self {
        let d=z.re*z.re+z.im*z.im;
        Self::new((self.re*z.re+self.im*z.im)/d,(self.im*z.re-self.re*z.im)/d)
    }
    fn finite(self) -> bool { self.re.is_finite() && self.im.is_finite() }
}

#[derive(Debug, Clone, PartialEq)]
pub enum BundleError {
    EmptyFrame, InvalidShape { expected: usize, actual: usize }, NonFiniteEntry,
    NonOrthonormalFrame { row: usize, col: usize, deviation: f64 },
    RankMismatch, SingularOverlap, TooFewFrames,
}
impl fmt::Display for BundleError {
    fn fmt(&self,f:&mut fmt::Formatter<'_>)->fmt::Result { write!(f,"{self:?}") }
}
impl std::error::Error for BundleError {}

/// Orthonormal frame for a rank-r subspace in an n-dimensional Hilbert space.
/// Entries are row-major with shape basis_dim × rank.
#[derive(Clone, Debug)]
pub struct BandFrame { basis_dim: usize, rank: usize, entries: Vec<Complex64> }

impl BandFrame {
    pub fn new(basis_dim:usize,rank:usize,entries:Vec<Complex64>,tolerance:f64)->Result<Self,BundleError>{
        if basis_dim==0 || rank==0 { return Err(BundleError::EmptyFrame); }
        let expected=basis_dim.checked_mul(rank).ok_or(BundleError::EmptyFrame)?;
        if entries.len()!=expected { return Err(BundleError::InvalidShape{expected,actual:entries.len()}); }
        if entries.iter().any(|z|!z.finite()) { return Err(BundleError::NonFiniteEntry); }
        let frame=Self{basis_dim,rank,entries};
        for a in 0..rank { for b in 0..rank {
            let mut inner=Complex64::default();
            for row in 0..basis_dim { inner=inner.add(frame.at(row,a).conj().mul(frame.at(row,b))); }
            let target=if a==b {Complex64::new(1.0,0.0)} else {Complex64::default()};
            let deviation=inner.sub(target).norm();
            if deviation>tolerance { return Err(BundleError::NonOrthonormalFrame{row:a,col:b,deviation}); }
        }}
        Ok(frame)
    }
    fn at(&self,row:usize,col:usize)->Complex64 { self.entries[row*self.rank+col] }
    pub fn basis_dim(&self)->usize { self.basis_dim }
    pub fn rank(&self)->usize { self.rank }
}

/// arg det(F_left† F_right): the U(1) determinant-line link phase.
pub fn determinant_link_phase(left:&BandFrame,right:&BandFrame)->Result<f64,BundleError>{
    if left.rank!=right.rank || left.basis_dim!=right.basis_dim { return Err(BundleError::RankMismatch); }
    let r=left.rank;
    let mut overlap=vec![Complex64::default();r*r];
    for a in 0..r { for b in 0..r {
        let mut z=Complex64::default();
        for n in 0..left.basis_dim { z=z.add(left.at(n,a).conj().mul(right.at(n,b))); }
        overlap[a*r+b]=z;
    }}
    let det=determinant(&mut overlap,r)?;
    if det.norm()<1.0e-12 { return Err(BundleError::SingularOverlap); }
    Ok(det.im.atan2(det.re))
}

/// Discretised closed-path holonomy. Repeat the initial frame at the end.
pub fn loop_holonomy(frames:&[BandFrame])->Result<f64,BundleError>{
    if frames.len()<2 { return Err(BundleError::TooFewFrames); }
    let mut phase=0.0;
    for pair in frames.windows(2) { phase+=determinant_link_phase(&pair[0],&pair[1])?; }
    Ok(wrap_phase(phase))
}

/// Oriented plaquette phase: bottom-left → bottom-right → top-right → top-left → start.
pub fn plaquette_phase(bl:&BandFrame,br:&BandFrame,tr:&BandFrame,tl:&BandFrame)->Result<f64,BundleError>{
    let p=determinant_link_phase(bl,br)?+determinant_link_phase(br,tr)?
        +determinant_link_phase(tr,tl)?+determinant_link_phase(tl,bl)?;
    Ok(wrap_phase(p))
}

fn wrap_phase(x:f64)->f64 {
    let tau=core::f64::consts::TAU;
    (x+core::f64::consts::PI).rem_euclid(tau)-core::f64::consts::PI
}
fn determinant(m:&mut[Complex64],n:usize)->Result<Complex64,BundleError>{
    let mut det=Complex64::new(1.0,0.0); let mut sign=1.0;
    for col in 0..n {
        let mut pivot=col;
        for row in col+1..n { if m[row*n+col].norm()>m[pivot*n+col].norm(){pivot=row;} }
        if m[pivot*n+col].norm()<1.0e-12 { return Ok(Complex64::default()); }
        if pivot!=col { for j in 0..n {m.swap(col*n+j,pivot*n+j);} sign = -sign; }
        let diagonal=m[col*n+col]; det=det.mul(diagonal);
        for row in col+1..n {
            let factor=m[row*n+col].div(diagonal);
            for j in col+1..n {m[row*n+j]=m[row*n+j].sub(factor.mul(m[col*n+j]));}
        }
    }
    Ok(det.scale(sign))
}

#[cfg(test)]
mod tests {
    use super::*;
    fn frame(angle:f64)->BandFrame {
        BandFrame::new(1,1,vec![Complex64::new(angle.cos(),angle.sin())],1e-10).unwrap()
    }
    #[test] fn link_phase_tracks_gauge_rotation(){
        let p=determinant_link_phase(&frame(0.0),&frame(0.37)).unwrap();
        assert!((p-0.37).abs()<1e-10);
    }
    #[test] fn closed_pure_gauge_winding_has_zero_phase_mod_two_pi(){
        let frames=[0.0,0.5,1.0,1.5,core::f64::consts::TAU].iter().map(|x|frame(*x)).collect::<Vec<_>>();
        assert!(loop_holonomy(&frames).unwrap().abs()<1e-10);
    }
    #[test] fn rejects_non_orthonormal_frames(){
        let r=BandFrame::new(2,1,vec![Complex64::new(0.5,0.0),Complex64::default()],1e-8);
        assert!(matches!(r,Err(BundleError::NonOrthonormalFrame{..})));
    }
    #[test] fn rank_two_determinant_link_is_defined(){
        let a=BandFrame::new(2,2,vec![Complex64::new(1.0,0.0),Complex64::default(),Complex64::default(),Complex64::new(1.0,0.0)],1e-10).unwrap();
        let b=BandFrame::new(2,2,vec![Complex64::new(0.0,1.0),Complex64::default(),Complex64::default(),Complex64::new(1.0,0.0)],1e-10).unwrap();
        assert!((determinant_link_phase(&a,&b).unwrap()-core::f64::consts::FRAC_PI_2).abs()<1e-10);
    }
}
