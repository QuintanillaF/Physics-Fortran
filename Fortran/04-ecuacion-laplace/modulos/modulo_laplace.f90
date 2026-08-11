MODULE modulo_laplace
        implicit none
        contains

SUBROUTINE resolver_laplace(V,n,L,TOL,max_iter,iter_final,convergencia)
        implicit none
        integer,intent(in)::n,max_iter
        real(8),intent(in):: L,TOL
        real(8),intent(inout)::V(n+1,n+1)
        integer,intent(out)::iter_final
        logical,intent(out)::convergencia
        integer:: i,j,k
        real(8)::h,error,V_old(n+1,n+1)

        h=L/n
        convergencia=.false.
        do k=1,max_iter
         V_old=V
         error=0.0d0

          do i=2,n
           do j=2,n
            V(i,j)= 0.25d0*(V(i+1,j)+V(i-1,j)+V(i,j+1)+V(i,j-1))
            error=max(error,abs(V(i,j)-V_old(i,j)))
           end do
          end do

          if(error<TOL)then
                  convergencia=.true.
                  exit
          end if
         end do
         iter_final=k
end SUBROUTINE resolver_laplace

SUBROUTINE laplace_fijos(V,n,L,TOL,max_iter,iter_final,convergencia,x1,x2,y_sup,y_inf)
        implicit none
        integer,intent(in)::n,max_iter,x1,x2,y_sup,y_inf
        real(8),intent(in)::L,TOL
        real(8),intent(inout)::V(n+1,n+1)
        integer,intent(out)::iter_final
        logical,intent(out)::convergencia
        integer::i,j,k
        real(8)::h,error,V_old(n+1,n+1)
        h=L/n
        convergencia=.false.

        do k=1,max_iter
         V_old=V
         error=0.0d0
         do i=2,n
          do j=2,n
           if((j==y_sup .or. j==y_inf) .and. i>=x1 .and. i<=x2) cycle

           V(i,j)=0.25d0*(V(i+1,j)+V(i-1,j)+V(i,j+1)+V(i,j-1))
           error=max(error,abs(V(i,j)-V_old(i,j)))
          end do
         end do

         if(error<TOL)then
                 convergencia=.true.
                 exit
         end if
        end do

        iter_final=k

end SUBROUTINE laplace_fijos

SUBROUTINE resolver_poisson(V,f,n,L,TOL,max_iter,iter_final,convergencia)
        implicit none
        integer,intent(in)::n,max_iter
        real(8),intent(in)::L,TOL
        real(8),intent(in)::f(n+1,n+1)
        real(8),intent(inout)::V(n+1,n+1)
        integer,intent(out)::iter_final
        logical,intent(out)::convergencia
        integer::i,j,k
        real(8)::h,error,V_old(n+1,n+1)

        h=L/n
        convergencia=.false.
        do k=1,max_iter
         V_old=V
         error=0.0d0
         
         do i=2,n
          do j=2,n
           V(i,j)=0.25d0*(V(i+1,j)+V(i-1,j)+V(i,j+1)+V(i,j-1)+h**2*f(i,j))
           error=max(error,abs(V(i,j)-V_old(i,j)))
          end do
         end do

         if(error<TOL)then
                 convergencia=.true.
                 exit
         end if
        end do

        iter_final=k

end SUBROUTINE resolver_poisson


end MODULE modulo_laplace
