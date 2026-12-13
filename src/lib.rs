use wasm_bindgen::prelude::*;
/// Approximate heliocentric Kepler orbit, J2000 mean elements.
/// Not a precision ephemeris; valid only for exploratory visualization.
#[wasm_bindgen]
pub fn orbit(index: usize, days: f64) -> Vec<f64> {
 let elements = [(0.387099,0.205636,7.005,252.251,77.458,48.330,87.969),(0.723336,0.006777,3.395,181.980,131.602,76.680,224.701),(1.000003,0.016711,0.000,100.464,102.937,0.0,365.256),(1.523710,0.093394,1.850,-4.553,-23.944,49.560,686.980),(5.202887,0.048386,1.304,34.397,14.728,100.474,4332.59),(9.536676,0.053862,2.486,49.954,92.599,113.662,10759.22),(19.189165,0.047257,0.773,313.238,170.954,74.017,30688.5),(30.069923,0.008590,1.770,-55.120,44.964,131.784,60182.0)];
 let Some(&(a,e,i,l,p,n,t)) = elements.get(index) else {return vec![]};
 let (i,l,p,n)=(f64::to_radians(i),f64::to_radians(l),f64::to_radians(p),f64::to_radians(n));
 let m=(l-p+std::f64::consts::TAU*days/t).rem_euclid(std::f64::consts::TAU);
 let mut u=m; for _ in 0..12 {u-=(u-e*u.sin()-m)/(1.0-e*u.cos());}
 let x=a*(u.cos()-e); let y=a*(1.0_f64-e*e).sqrt()*u.sin();
 let w=p-n; let q=x*w.cos()-y*w.sin(); let s=x*w.sin()+y*w.cos();
 vec![q*n.cos()-s*i.cos()*n.sin(),s*i.sin(),q*n.sin()+s*i.cos()*n.cos()]
}
#[cfg(test)]
mod tests {use super::*; #[test] fn earth_radius(){let p=orbit(2,0.0);let r=p.iter().map(|x|x*x).sum::<f64>().sqrt();assert!((0.98..1.02).contains(&r));} #[test] fn invalid(){assert!(orbit(8,0.0).is_empty());}}
