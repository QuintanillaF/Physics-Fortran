program ejercicio4_2_c
        use modulo_leer
        use modulo_laplace
        implicit none

        integer::n,max_iter,i,j,iter_final,nparam
        real(8)::L,TOL,h,eps0,rho0
        real(8),allocatable::V(:,:),f(:,:),parametros(:)
        logical::convergencia
        integer::x1,x2,y1_sup,y1_inf
        

        call leer_filas_reales("entrada4_2_c.dat",parametros,nparam)
        if (nparam<5)then
                print*,"faltan parametros"
                stop
        end if

        L=parametros(1)
        n=int(parametros(2))
        TOL=parametros(3)
        max_iter=int(parametros(4))
        rho0=parametros(5)

        allocate(V(n+1,n+1),f(n+1,n+1))
        V=0.0d0
        f=0.0d0
        h=L/n
        eps0=8.854187817d-12

        x1=n/8
        x2=7*n/8
        y1_sup=5*n/8
        y1_inf=2*n/8

        do i=1,n+1
         do j=1,n+1
          if (j == y1_sup .and. i >= x1 .and. i <= x2) then
                 f(i,j)=-rho0/eps0
         else if(j == y1_inf .and. i >= x1 .and. i <= x2) then
                 f(i,j) = +rho0 / eps0
         else
                 f(i,j)=0.0d0
         end if
         end do
        end do

        do i=1,n+1
         V(i,1)=0.0d0
         V(i,n+1)=0.0d0
         V(1,i)=-0.0d0
         V(n+1,i)=0.0d0
        end do


        call resolver_poisson(V, f, n, L, TOL, max_iter, iter_final, convergencia)
        
        if(convergencia)then
                print*,"Convergencia en ",iter_final,"iteraciones"
        else
                print*,"No convergio tras",iter_final,"iteraciones"
        end if

        open(unit=10,file="4_2_c.dat",status="replace")
		do j = n+1, 1, -1
			do i = 1, n+1
				write(10,*) (i-1)*h, (j-1)*h, V(i,j)
			end do
			write(10,*)
		end do

        close(10)

end program ejercicio4_2_c
         

